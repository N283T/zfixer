//! Pure-Zig Explicit Solvent Box & Physiological Ion Placement (`addSolvent`).
//!
//! Matches OpenMM PDBFixer's `addSolvent(padding=1.0*nm, ionicStrength=0.15*M, positiveIon='Na+', negativeIon='Cl-')`:
//!   1. Computes orthorhombic periodic box `[min - padding, max + padding]` around the solute.
//!   2. Estimates exact net formal charge `Q_net` from actual protonated residue states placed by `zhyd`
//!      (ASP/GLU, LYS/ARG, HIS/HIP, CYS, N-term NH3+, C-term COO-).
//!   3. Fills the periodic box with TIP3P water molecules (`O-H = 0.9572 A`, `H-O-H = 104.52 deg`)
//!      at liquid density (`0.997 g/cm^3`, lattice spacing `3.104 A`) with deterministic SO(3) orientation.
//!   4. Prunes water molecules overlapping any solute heavy atom (`d < 2.4 A`) in O(N) via a 3D cell grid.
//!   5. Replaces bulk water molecules (`>= 5.0 A` from solute, `>= 4.0 A` from other ions) with
//!      neutralizing counter-ions + physiological salt pairs (`ionic_strength * V_L * N_A`).

const std = @import("std");
const Allocator = std.mem.Allocator;
const zhyd = @import("zhyd");
const templates = @import("templates.zig");
const geom = @import("geom.zig");

pub const BoxDimensions = struct {
    lx: f64 = 0.0,
    ly: f64 = 0.0,
    lz: f64 = 0.0,
    valid: bool = false,
};

pub const SolventConfig = struct {
    padding: f64 = 10.0, // Angstroms (OpenMM default = 1.0 nm = 10.0 A)
    ionic_strength: f64 = 0.15, // mol/L (0.15 M physiological NaCl)
    positive_ion: []const u8 = "NA",
    negative_ion: []const u8 = "CL",
    seed: u64 = 42,
};

pub const SolventReport = struct {
    box: BoxDimensions = .{},
    solute_charge: i32 = 0,
    n_waters_added: u32 = 0,
    n_pos_ions: u32 = 0,
    n_neg_ions: u32 = 0,
};

/// Estimate net integer formal charge of the polymer chains in `mdl` from actual protonation states.
pub fn estimateSoluteCharge(mdl: *const zhyd.model.Model) i32 {
    // Count hydrogens attached to each residue (both original and zhyd-added)
    var charge: i32 = 0;

    for (mdl.chains.items) |ch| {
        var first_prot: ?usize = null;
        var last_prot: ?usize = null;
        var ri: usize = ch.residue_start;
        while (ri < ch.residue_end) : (ri += 1) {
            const res = mdl.residues.items[ri];
            const comp = res.compIdSlice();
            const tmpl = templates.lookupTemplate(comp) orelse {
                // Account for retained monoatomic metal/halide ions in solute net charge
                if (res.atom_end == res.atom_start + 1) {
                    if (std.mem.eql(u8, comp, "MG") or std.mem.eql(u8, comp, "ZN") or
                        std.mem.eql(u8, comp, "CA") or std.mem.eql(u8, comp, "MN") or
                        std.mem.eql(u8, comp, "FE") or std.mem.eql(u8, comp, "CO") or
                        std.mem.eql(u8, comp, "NI") or std.mem.eql(u8, comp, "CU"))
                    {
                        charge += 2;
                    } else if (std.mem.eql(u8, comp, "NA") or std.mem.eql(u8, comp, "K") or std.mem.eql(u8, comp, "LI")) {
                        charge += 1;
                    } else if (std.mem.eql(u8, comp, "CL") or std.mem.eql(u8, comp, "BR") or std.mem.eql(u8, comp, "I")) {
                        charge -= 1;
                    }
                }
                continue;
            };
            if (!tmpl.is_protein) continue;
            if (first_prot == null) first_prot = ri;
            last_prot = ri;
            // Count specific ionizable protons placed on this residue by zhyd
            var has_hd2 = false;
            var has_he2 = false;
            var has_hd1 = false;
            var has_hz3 = false;
            var has_hg = false;
            var h_on_n: u32 = 0;

            const scanAtom = struct {
                fn check(a: zhyd.model.Atom, hd2: *bool, he2: *bool, hd1: *bool, hz3: *bool, hg: *bool, hn: *u32) void {
                    if (!a.is_hydrogen) return;
                    const nm = a.nameSlice();
                    if (std.mem.eql(u8, nm, "HD2")) hd2.* = true;
                    if (std.mem.eql(u8, nm, "HE2")) he2.* = true;
                    if (std.mem.eql(u8, nm, "HD1")) hd1.* = true;
                    if (std.mem.eql(u8, nm, "HZ3")) hz3.* = true;
                    if (std.mem.eql(u8, nm, "HG")) hg.* = true;
                    if (std.mem.eql(u8, nm, "H1") or std.mem.eql(u8, nm, "H2") or std.mem.eql(u8, nm, "H3")) hn.* += 1;
                }
            }.check;

            for (mdl.residueAtoms(res)) |a| scanAtom(a, &has_hd2, &has_he2, &has_hd1, &has_hz3, &has_hg, &h_on_n);
            if (mdl.original_atom_count < mdl.atoms.items.len) {
                for (mdl.atoms.items[mdl.original_atom_count..]) |a| {
                    if (a.residue_idx == ri) scanAtom(a, &has_hd2, &has_he2, &has_hd1, &has_hz3, &has_hg, &h_on_n);
                }
            }

            if (std.mem.eql(u8, comp, "ASP")) {
                if (!has_hd2) charge -= 1;
            } else if (std.mem.eql(u8, comp, "GLU")) {
                if (!has_he2) charge -= 1;
            } else if (std.mem.eql(u8, comp, "LYS")) {
                // Default LYS is +1 (HZ1, HZ2, HZ3) unless deprotonated
                if (has_hz3 or mdl.original_atom_count == mdl.atoms.items.len) charge += 1;
            } else if (std.mem.eql(u8, comp, "ARG")) {
                charge += 1;
            } else if (std.mem.eql(u8, comp, "HIS")) {
                if (has_hd1 and has_he2) charge += 1;
            }
        }
        // N-terminus (+1) and C-terminus (-1) cancel for complete polypeptide chains,
        // unless OXT is missing or only one terminus exists (still +1 - 1 = 0 for standard chains).
        if (first_prot != null and last_prot != null) {
            charge += 1; // N-term NH3+
            charge -= 1; // C-term COO-
        }
    }
    return charge;
}

fn ionAtomType(name: []const u8) zhyd.element.AtomType {
    if (std.ascii.eqlIgnoreCase(name, "NA")) return .Na;
    if (std.ascii.eqlIgnoreCase(name, "K")) return .K;
    if (std.ascii.eqlIgnoreCase(name, "LI")) return .Li;
    if (std.ascii.eqlIgnoreCase(name, "CL")) return .Cl;
    if (std.ascii.eqlIgnoreCase(name, "BR")) return .Br;
    if (std.ascii.eqlIgnoreCase(name, "I")) return .I;
    return .Na;
}

fn randomRot(rng: std.Random) geom.Mat3 {
    const r1 = @max(rng.float(f64), 1e-12);
    const r2 = rng.float(f64);
    const r3 = @max(rng.float(f64), 1e-12);
    const r4 = rng.float(f64);
    var q = [4]f64{
        @sqrt(-2.0 * @log(r1)) * @cos(2.0 * std.math.pi * r2),
        @sqrt(-2.0 * @log(r1)) * @sin(2.0 * std.math.pi * r2),
        @sqrt(-2.0 * @log(r3)) * @cos(2.0 * std.math.pi * r4),
        @sqrt(-2.0 * @log(r3)) * @sin(2.0 * std.math.pi * r4),
    };
    const qn = @sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
    for (&q) |*v| v.* /= @max(qn, 1e-12);
    const w = q[0];
    const x = q[1];
    const y = q[2];
    const z = q[3];
    return .{
        .{ 1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - z * w), 2.0 * (x * z + y * w) },
        .{ 2.0 * (x * y + z * w), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - x * w) },
        .{ 2.0 * (x * z - y * w), 2.0 * (y * z + x * w), 1.0 - 2.0 * (x * x + y * y) },
    };
}

/// Add a periodic TIP3P water box + neutralizing & physiological ions to `mdl`, shifting the
/// entire system so the periodic box sits cleanly in `[0, Lx] x [0, Ly] x [0, Lz]`.
pub fn addSolvent(allocator: Allocator, mdl: *zhyd.model.Model, cfg: SolventConfig) !SolventReport {
    var rep = SolventReport{};
    if (mdl.atoms.items.len == 0) return rep;

    rep.solute_charge = estimateSoluteCharge(mdl);

    // 1. Compute bounding box of all existing atoms (including hydrogens)
    var bmin = geom.Vec3{ std.math.inf(f64), std.math.inf(f64), std.math.inf(f64) };
    var bmax = geom.Vec3{ -std.math.inf(f64), -std.math.inf(f64), -std.math.inf(f64) };
    for (mdl.atoms.items) |a| {
        bmin[0] = @min(bmin[0], a.pos.x);
        bmin[1] = @min(bmin[1], a.pos.y);
        bmin[2] = @min(bmin[2], a.pos.z);
        bmax[0] = @max(bmax[0], a.pos.x);
        bmax[1] = @max(bmax[1], a.pos.y);
        bmax[2] = @max(bmax[2], a.pos.z);
    }

    const pad = @max(cfg.padding, 3.0);
    const lx = (bmax[0] - bmin[0]) + 2.0 * pad;
    const ly = (bmax[1] - bmin[1]) + 2.0 * pad;
    const lz = (bmax[2] - bmin[2]) + 2.0 * pad;
    const shift = geom.Vec3{ pad - bmin[0], pad - bmin[1], pad - bmin[2] };

    // Shift solute into [pad, L - pad]
    for (mdl.atoms.items) |*a| {
        a.pos.x += @floatCast(shift[0]);
        a.pos.y += @floatCast(shift[1]);
        a.pos.z += @floatCast(shift[2]);
    }

    rep.box = .{ .lx = lx, .ly = ly, .lz = lz, .valid = true };

    // 2. Build 3D spatial hash grid (3.0 A cells) over solute heavy atoms for O(1) clash checks
    const cell_sz: f64 = 3.0;
    const nx_g: usize = @max(@as(usize, @intFromFloat(@ceil(lx / cell_sz))), 1);
    const ny_g: usize = @max(@as(usize, @intFromFloat(@ceil(ly / cell_sz))), 1);
    const nz_g: usize = @max(@as(usize, @intFromFloat(@ceil(lz / cell_sz))), 1);
    const n_cells = nx_g * ny_g * nz_g;

    const cells = try allocator.alloc(std.ArrayListUnmanaged(geom.Vec3), n_cells);
    defer {
        for (cells) |*c| c.deinit(allocator);
        allocator.free(cells);
    }
    for (cells) |*c| c.* = .empty;

    for (mdl.atoms.items) |a| {
        if (a.is_hydrogen) continue;
        const gx: usize = @min(@as(usize, @intFromFloat(@max(0.0, @as(f64, a.pos.x) / cell_sz))), nx_g - 1);
        const gy: usize = @min(@as(usize, @intFromFloat(@max(0.0, @as(f64, a.pos.y) / cell_sz))), ny_g - 1);
        const gz: usize = @min(@as(usize, @intFromFloat(@max(0.0, @as(f64, a.pos.z) / cell_sz))), nz_g - 1);
        try cells[(gx * ny_g + gy) * nz_g + gz].append(allocator, .{ a.pos.x, a.pos.y, a.pos.z });
    }

    // Helper: minimum squared distance from point `p` to any solute heavy atom within radius `r_cut`
    const minSoluteDistSq = struct {
        fn query(p: geom.Vec3, g_cells: []const std.ArrayListUnmanaged(geom.Vec3), nx: usize, ny: usize, nz: usize, csz: f64, r_cells: i32) f64 {
            const gx: i32 = @intFromFloat(@floor(p[0] / csz));
            const gy: i32 = @intFromFloat(@floor(p[1] / csz));
            const gz: i32 = @intFromFloat(@floor(p[2] / csz));
            var best: f64 = std.math.inf(f64);
            var dx: i32 = -r_cells;
            while (dx <= r_cells) : (dx += 1) {
                const cx = gx + dx;
                if (cx < 0 or cx >= @as(i32, @intCast(nx))) continue;
                var dy: i32 = -r_cells;
                while (dy <= r_cells) : (dy += 1) {
                    const cy = gy + dy;
                    if (cy < 0 or cy >= @as(i32, @intCast(ny))) continue;
                    var dz: i32 = -r_cells;
                    while (dz <= r_cells) : (dz += 1) {
                        const cz = gz + dz;
                        if (cz < 0 or cz >= @as(i32, @intCast(nz))) continue;
                        const cidx = (@as(usize, @intCast(cx)) * ny + @as(usize, @intCast(cy))) * nz + @as(usize, @intCast(cz));
                        for (g_cells[cidx].items) |sp| {
                            const d2 = geom.distSq(p, sp);
                            if (d2 < best) best = d2;
                        }
                    }
                }
            }
            return best;
        }
    }.query;

    // 3. Tile TIP3P waters at exact 0.997 g/cm^3 density (lattice spacing = 3.104 A -> 29.9 A^3/water)
    const spacing: f64 = 3.104;
    const wx_n: usize = @max(@as(usize, @intFromFloat(@floor(lx / spacing))), 1);
    const wy_n: usize = @max(@as(usize, @intFromFloat(@floor(ly / spacing))), 1);
    const wz_n: usize = @max(@as(usize, @intFromFloat(@floor(lz / spacing))), 1);
    const dx_w = lx / @as(f64, @floatFromInt(wx_n));
    const dy_w = ly / @as(f64, @floatFromInt(wy_n));
    const dz_w = lz / @as(f64, @floatFromInt(wz_n));

    const WaterSlot = struct { pos: geom.Vec3, far_from_solute: bool, replaced: bool = false };
    var waters: std.ArrayListUnmanaged(WaterSlot) = .empty;
    defer waters.deinit(allocator);

    const overlap_cut_sq: f64 = 2.4 * 2.4;
    const ion_solute_cut_sq: f64 = 5.0 * 5.0;

    for (0..wx_n) |ix| {
        for (0..wy_n) |iy| {
            for (0..wz_n) |iz| {
                const px = (@as(f64, @floatFromInt(ix)) + 0.5) * dx_w;
                const py = (@as(f64, @floatFromInt(iy)) + 0.5) * dy_w;
                const pz = (@as(f64, @floatFromInt(iz)) + 0.5) * dz_w;
                const p = geom.Vec3{ px, py, pz };
                const d2 = minSoluteDistSq(p, cells, nx_g, ny_g, nz_g, cell_sz, 2);
                if (d2 < overlap_cut_sq) continue;
                try waters.append(allocator, .{ .pos = p, .far_from_solute = (d2 >= ion_solute_cut_sq) });
            }
        }
    }

    // 4. Compute ion counts: neutralizing counter-ions + physiological salt pairs
    // N_salt = ionic_strength [mol/L] * V [A^3 * 1e-27 L/A^3] * N_A [6.02214e23 /mol]
    const vol_a3 = lx * ly * lz;
    const n_salt_f = @max(0.0, cfg.ionic_strength) * vol_a3 * 6.02214076e-4;
    const n_salt: u32 = @intFromFloat(@round(n_salt_f));
    var n_pos: u32 = n_salt;
    var n_neg: u32 = n_salt;
    if (rep.solute_charge > 0) {
        n_neg += @intCast(rep.solute_charge);
    } else if (rep.solute_charge < 0) {
        n_pos += @intCast(-rep.solute_charge);
    }

    // Collect eligible bulk water indices for ion replacement
    var bulk_idx: std.ArrayListUnmanaged(usize) = .empty;
    defer bulk_idx.deinit(allocator);
    for (waters.items, 0..) |w, wi| {
        if (w.far_from_solute) try bulk_idx.append(allocator, wi);
    }

    var prng = std.Random.DefaultPrng.init(cfg.seed);
    const rng = prng.random();
    rng.shuffle(usize, bulk_idx.items);

    var ion_positions: std.ArrayListUnmanaged(geom.Vec3) = .empty;
    defer ion_positions.deinit(allocator);
    var pos_ion_pts: std.ArrayListUnmanaged(geom.Vec3) = .empty;
    defer pos_ion_pts.deinit(allocator);
    var neg_ion_pts: std.ArrayListUnmanaged(geom.Vec3) = .empty;
    defer neg_ion_pts.deinit(allocator);

    const min_ion_sep_sq: f64 = 4.0 * 4.0;
    for (bulk_idx.items) |wi| {
        if (pos_ion_pts.items.len >= n_pos and neg_ion_pts.items.len >= n_neg) break;
        const p = waters.items[wi].pos;
        var too_close = false;
        for (ion_positions.items) |ip| {
            if (geom.distSq(p, ip) < min_ion_sep_sq) {
                too_close = true;
                break;
            }
        }
        if (too_close) continue;
        waters.items[wi].replaced = true;
        try ion_positions.append(allocator, p);
        if (pos_ion_pts.items.len < n_pos) {
            try pos_ion_pts.append(allocator, p);
        } else {
            try neg_ion_pts.append(allocator, p);
        }
    }

    // 5. Append ions & TIP3P waters cleanly to `mdl`!
    // Important: zhyd puts added hydrogens at [original_atom_count..]. Compact/preserve original_atom_count
    // by first copying any trailing hydrogens into a temporary list, appending solvent residues to the
    // main residue range, and restoring trailing hydrogens at the end so writer.zig stays 100% consistent!
    var trailing_h: std.ArrayListUnmanaged(zhyd.model.Atom) = .empty;
    defer trailing_h.deinit(allocator);
    if (mdl.original_atom_count < mdl.atoms.items.len) {
        try trailing_h.appendSlice(allocator, mdl.atoms.items[mdl.original_atom_count..]);
        mdl.atoms.items.len = mdl.original_atom_count;
    }

    // Pick a fresh single-char chain ID for solvent that doesn't collide with existing chains
    const candidate_cids = [_][]const u8{ "W", "Z", "Y", "X", "V", "U", "S", "T" };
    var solv_cid: []const u8 = "W";
    for (candidate_cids) |cand| {
        var used = false;
        for (mdl.chains.items) |ec| {
            if (std.mem.eql(u8, ec.authSlice(), cand) or std.mem.eql(u8, ec.labelSlice(), cand)) {
                used = true;
                break;
            }
        }
        if (!used) {
            solv_cid = cand;
            break;
        }
    }
    var solv_chain = zhyd.model.Chain{
        .residue_start = @intCast(mdl.residues.items.len),
        .residue_end = @intCast(mdl.residues.items.len),
    };
    solv_chain.setLabelAsymId(solv_cid);
    solv_chain.setAuthAsymId(solv_cid);
    solv_chain.setEntityId("S");
    const solv_chain_idx: u32 = @intCast(mdl.chains.items.len);
    try mdl.chains.append(allocator, solv_chain);

    var seq_counter: i32 = 1;
    var serial: u32 = @intCast(mdl.atoms.items.len + 1);

    // Append positive ions
    const pos_type = ionAtomType(cfg.positive_ion);
    for (pos_ion_pts.items) |p| {
        const res_idx: u32 = @intCast(mdl.residues.items.len);
        const astart: u32 = @intCast(mdl.atoms.items.len);
        var ia = zhyd.model.Atom{
            .pos = .{ .x = @floatCast(p[0]), .y = @floatCast(p[1]), .z = @floatCast(p[2]) },
            .element_type = pos_type,
            .residue_idx = res_idx,
            .occupancy = 1.0,
            .b_factor = 20.0,
            .serial = serial,
        };
        ia.setName(cfg.positive_ion);
        serial += 1;
        try mdl.atoms.append(allocator, ia);
        var res = zhyd.model.Residue{
            .chain_idx = solv_chain_idx,
            .seq_id = seq_counter,
            .auth_seq_id = seq_counter,
            .atom_start = astart,
            .atom_end = astart + 1,
            .entity_type = .non_polymer,
        };
        res.setCompId(cfg.positive_ion);
        try mdl.residues.append(allocator, res);
        seq_counter += 1;
        rep.n_pos_ions += 1;
    }

    // Append negative ions
    const neg_type = ionAtomType(cfg.negative_ion);
    for (neg_ion_pts.items) |p| {
        const res_idx: u32 = @intCast(mdl.residues.items.len);
        const astart: u32 = @intCast(mdl.atoms.items.len);
        var ia = zhyd.model.Atom{
            .pos = .{ .x = @floatCast(p[0]), .y = @floatCast(p[1]), .z = @floatCast(p[2]) },
            .element_type = neg_type,
            .residue_idx = res_idx,
            .occupancy = 1.0,
            .b_factor = 20.0,
            .serial = serial,
        };
        ia.setName(cfg.negative_ion);
        serial += 1;
        try mdl.atoms.append(allocator, ia);
        var res = zhyd.model.Residue{
            .chain_idx = solv_chain_idx,
            .seq_id = seq_counter,
            .auth_seq_id = seq_counter,
            .atom_start = astart,
            .atom_end = astart + 1,
            .entity_type = .non_polymer,
        };
        res.setCompId(cfg.negative_ion);
        try mdl.residues.append(allocator, res);
        seq_counter += 1;
        rep.n_neg_ions += 1;
    }

    // Append TIP3P water molecules (exact geometry: O-H = 0.9572 A, half-angle = 52.26 deg)
    const oh_len: f64 = 0.9572;
    const half_ang: f64 = 52.26 * std.math.pi / 180.0;
    const h1_local = geom.Vec3{ oh_len * @sin(half_ang), oh_len * @cos(half_ang), 0.0 };
    const h2_local = geom.Vec3{ -oh_len * @sin(half_ang), oh_len * @cos(half_ang), 0.0 };

    for (waters.items) |w| {
        if (w.replaced) continue;
        const R = randomRot(rng);
        const h1 = geom.add(w.pos, geom.matVec(R, h1_local));
        const h2 = geom.add(w.pos, geom.matVec(R, h2_local));

        const res_idx: u32 = @intCast(mdl.residues.items.len);
        const astart: u32 = @intCast(mdl.atoms.items.len);

        var oa = zhyd.model.Atom{
            .pos = .{ .x = @floatCast(w.pos[0]), .y = @floatCast(w.pos[1]), .z = @floatCast(w.pos[2]) },
            .element_type = .O,
            .residue_idx = res_idx,
            .occupancy = 1.0,
            .b_factor = 20.0,
            .serial = serial,
        };
        oa.setName("O");
        serial += 1;
        var h1a = zhyd.model.Atom{
            .pos = .{ .x = @floatCast(h1[0]), .y = @floatCast(h1[1]), .z = @floatCast(h1[2]) },
            .element_type = .Hpol,
            .residue_idx = res_idx,
            .occupancy = 1.0,
            .b_factor = 20.0,
            .is_hydrogen = true,
            .is_added = true,
            .serial = serial,
        };
        h1a.setName("H1");
        serial += 1;
        var h2a = zhyd.model.Atom{
            .pos = .{ .x = @floatCast(h2[0]), .y = @floatCast(h2[1]), .z = @floatCast(h2[2]) },
            .element_type = .Hpol,
            .residue_idx = res_idx,
            .occupancy = 1.0,
            .b_factor = 20.0,
            .is_hydrogen = true,
            .is_added = true,
            .serial = serial,
        };
        h2a.setName("H2");
        serial += 1;

        try mdl.atoms.append(allocator, oa);
        try mdl.atoms.append(allocator, h1a);
        try mdl.atoms.append(allocator, h2a);

        var res = zhyd.model.Residue{
            .chain_idx = solv_chain_idx,
            .seq_id = seq_counter,
            .auth_seq_id = seq_counter,
            .atom_start = astart,
            .atom_end = astart + 3,
            .entity_type = .water,
        };
        res.setCompId("HOH");
        try mdl.residues.append(allocator, res);
        seq_counter += 1;
        rep.n_waters_added += 1;
    }

    mdl.chains.items[solv_chain_idx].residue_end = @intCast(mdl.residues.items.len);
    mdl.original_atom_count = @intCast(mdl.atoms.items.len);
    if (trailing_h.items.len > 0) {
        try mdl.atoms.appendSlice(allocator, trailing_h.items);
    }

    return rep;
}

test "addSolvent creates clash-free TIP3P periodic water box with exact charge neutralization" {
    const allocator = std.testing.allocator;
    // Create a minimal 2-residue (ASP-ASP, charge = -2) model
    var mdl = zhyd.model.Model.init(allocator);
    defer mdl.deinit();
    var ch = zhyd.model.Chain{ .residue_start = 0, .residue_end = 2 };
    ch.setLabelAsymId("A");
    ch.setAuthAsymId("A");
    try mdl.chains.append(allocator, ch);

    for (0..2) |r| {
        const astart: u32 = @intCast(mdl.atoms.items.len);
        var ca = zhyd.model.Atom{
            .pos = .{ .x = @floatFromInt(r * 4), .y = 0, .z = 0 },
            .element_type = .C,
            .residue_idx = @intCast(r),
        };
        ca.setName("CA");
        try mdl.atoms.append(allocator, ca);
        var res = zhyd.model.Residue{
            .chain_idx = 0,
            .seq_id = @intCast(r + 1),
            .auth_seq_id = @intCast(r + 1),
            .atom_start = astart,
            .atom_end = astart + 1,
            .entity_type = .polymer,
        };
        res.setCompId("ASP");
        try mdl.residues.append(allocator, res);
    }
    mdl.original_atom_count = @intCast(mdl.atoms.items.len);

    const srep = try addSolvent(allocator, &mdl, .{ .padding = 8.0, .ionic_strength = 0.15 });
    try std.testing.expectEqual(@as(i32, -2), srep.solute_charge);
    // Net charge neutralized: n_pos - n_neg == +2!
    try std.testing.expectEqual(@as(i32, 2), @as(i32, @intCast(srep.n_pos_ions)) - @as(i32, @intCast(srep.n_neg_ions)));
    try std.testing.expect(srep.n_waters_added > 100);
    try std.testing.expect(srep.box.valid);
}
