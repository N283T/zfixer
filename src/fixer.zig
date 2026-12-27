//! Core Pure-Zig PDBFixer Engine (`zfixer`) powered by `zhyd` + `zchem`.
//!
//! Pipeline stages (all operating directly in-memory on `zhyd.model.Model`, zero Python/OpenMM):
//!   1. Parse PDB / mmCIF / `.gz` + SEQRES / MODRES / `_entity_poly_seq` metadata
//!   2. Resolve alternate conformations (`altloc`: highest occupancy, tie-break 'A') & chain filters
//!   3. Replace nonstandard residues (126+ PDBFixer substitutions + MODRES, e.g. MSE->MET, SEP->SER)
//!   4. Filter heterogens & waters (`all`, `water`, `ligands`, `none`)
//!   5. Apply user point mutations (`--mutate A:ALA-42-VAL`)
//!   6. Detect & insert missing internal loops (`SEQRES` Gotoh alignment + unoccupied arc + CG relax)
//!   7. Detect & rebuild missing heavy atoms + C-terminal `OXT` (exact Kabsch SVD + clash-avoiding chi1
//!      rotamer sweep + local bond/clash CG relaxer with 0.000 A drift on original experimental atoms!)
//!   8. Detect disulfide bonds (`CYS SG-SG <= 2.5 A`)
//!   9. Add & optimize hydrogens at target `--ph` directly via `zhyd` (`reduce`-grade Asn/Gln/His
//!      flips + OH/SH/NH3+ H-bond rotators + pKa titration via `zhyd` / optional PROPKA 3.5.1!)
//!  10. Optional `zchem`-powered PoseBusters physical/chemical ligand validation (`--validate-poses`)
//!  11. Optional periodic TIP3P water box + charge-neutralizing physiological ions (`--add-solvent`)

const std = @import("std");
const Allocator = std.mem.Allocator;
const zhyd = @import("zhyd");
const zchem = @import("zchem");
const templates = @import("templates.zig");
const geom = @import("geom.zig");
const seqres = @import("seqres.zig");
const posebusters = @import("posebusters.zig");
const solvent = @import("solvent.zig");
const writer = @import("writer.zig");

pub const LoopEngine = enum {
    geometric, // Fast CPU-only unoccupied-arc + CG loop builder (default)
    zfold, // Neural diffusion loop completion via `zfold --inpaint` (PATCHR++)
};

pub const HeterogenPolicy = enum {
    all, // keep all heterogens & waters
    water, // keep water only, remove non-water heterogens (PDBFixer keepWater=True)
    ligands, // keep non-buffer ligands & metals, strip waters & crystallization buffers
    none, // remove all heterogens & waters (PDBFixer keepWater=False)
};

pub const MutationSpec = struct {
    chain_id: []const u8,
    res_seq: i32,
    new_comp: []const u8,
};

pub const FixConfig = struct {
    model_num: u32 = 1,
    keep_chains: []const []const u8 = &.{},
    remove_chains: []const []const u8 = &.{},
    replace_nonstandard: bool = true,
    heterogens: HeterogenPolicy = .all,
    mutations: []const MutationSpec = &.{},
    add_missing_residues: bool = true,
    skip_terminal_loops: bool = true,
    max_loop_len: u32 = 30,
    loop_engine: LoopEngine = .geometric,
    zfold_bin: ?[]const u8 = null,
    zfold_model: []const u8 = "boltz2",
    zfold_quant: []const u8 = "bf16",
    zfold_device: []const u8 = "auto",
    zfold_threads: ?u32 = null,
    zfold_steps: ?u32 = null,
    add_missing_atoms: bool = true,
    add_terminal_oxt: bool = true,
    add_hydrogens: bool = true,
    ccd_path: ?[]const u8 = null,
    ccd_dict: ?*const zhyd.ccd.ComponentDict = null, // preloaded read-only CCD dict (caller owns lifetime)
    ph: f32 = 7.0,
    use_pka: bool = true,
    optimize_hydrogens: bool = true,
    flip_asn_gln_his: bool = true,
    opt_threads: u32 = 0, // 0 = auto; batch workers pass 1 to avoid oversubscription
    add_water_hydrogens: bool = false,
    add_solvent: bool = false,
    solvent_cfg: solvent.SolventConfig = .{},
    validate_poses: bool = false,
    quiet: bool = false,
};

pub const FixReport = struct {
    allocator: Allocator,
    n_altlocs_removed: u32 = 0,
    n_chains_removed: u32 = 0,
    n_nonstandard_replaced: u32 = 0,
    n_heterogens_removed: u32 = 0,
    n_mutations_applied: u32 = 0,
    n_missing_loops_built: u32 = 0,
    n_missing_residues_added: u32 = 0,
    used_zfold_inpaint: bool = false,
    n_holo_ligands_conditioned: u32 = 0,
    n_missing_heavy_atoms_added: u32 = 0,
    n_oxt_added: u32 = 0,
    n_disulfides: u32 = 0,
    n_hydrogens_added: u32 = 0,
    n_distance_derived: u32 = 0,
    n_movers_optimized: u32 = 0,
    solvent: solvent.SolventReport = .{},
    n_final_chains: u32 = 0,
    n_final_residues: u32 = 0,
    n_final_atoms: u32 = 0,
    disulfides: []writer.DisulfideBond = &.{},
    pose_reports: []posebusters.PoseReport = &.{},

    pub fn deinit(self: *FixReport) void {
        if (self.disulfides.len > 0) self.allocator.free(self.disulfides);
        if (self.pose_reports.len > 0) self.allocator.free(self.pose_reports);
        self.* = undefined;
    }
};

fn atomicNumToAtomType(z: u8) zhyd.element.AtomType {
    return switch (z) {
        1 => .H,
        6 => .C,
        7 => .N,
        8 => .O,
        9 => .F,
        15 => .P,
        16 => .S,
        17 => .Cl,
        34 => .Se,
        35 => .Br,
        53 => .I,
        5 => .B,
        14 => .Si,
        33 => .As,
        37 => .Rb,
        38 => .Sr,
        42 => .Mo,
        47 => .Ag,
        48 => .Cd,
        50 => .Sn,
        55 => .Cs,
        56 => .Ba,
        74 => .W,
        78 => .Pt,
        79 => .Au,
        80 => .Hg,
        82 => .Pb,
        92 => .U,
        else => .C,
    };
}

/// Editable per-residue working representation making insertions/deletions O(1) and clean.
const WorkRes = struct {
    comp_id: [5]u8 = @splat(' '),
    comp_len: u8 = 0,
    chain_id: [4]u8 = @splat(' '),
    chain_len: u8 = 0,
    seq_id: i32 = 0,
    ins_code: u8 = ' ',
    is_chain_break_before: bool = false,
    entity_type: zhyd.model.residue.EntityType = .unknown,
    atoms: std.ArrayListUnmanaged(zhyd.model.Atom) = .empty,
    /// Per-atom flag: true if newly synthesized (movable during CG relax); false if original experimental atom (frozen!).
    is_new: std.ArrayListUnmanaged(bool) = .empty,

    fn compSlice(self: *const WorkRes) []const u8 {
        return self.comp_id[0..self.comp_len];
    }
    fn setComp(self: *WorkRes, s: []const u8) void {
        self.comp_id = @splat(' ');
        const n = @min(s.len, 5);
        @memcpy(self.comp_id[0..n], s[0..n]);
        self.comp_len = @intCast(n);
    }
    fn chainSlice(self: *const WorkRes) []const u8 {
        return self.chain_id[0..self.chain_len];
    }
    fn setChain(self: *WorkRes, s: []const u8) void {
        self.chain_id = @splat(' ');
        const n = @min(s.len, 4);
        @memcpy(self.chain_id[0..n], s[0..n]);
        self.chain_len = @intCast(n);
    }
    fn findAtom(self: *const WorkRes, name: []const u8) ?usize {
        for (self.atoms.items, 0..) |*a, i| {
            if (std.mem.eql(u8, a.nameSlice(), name)) return i;
        }
        return null;
    }
    fn deinit(self: *WorkRes, allocator: Allocator) void {
        self.atoms.deinit(allocator);
        self.is_new.deinit(allocator);
    }
};

pub const FixResult = struct {
    model: zhyd.model.Model,
    report: FixReport,
};

/// Load a Chemical Component Dictionary from a `.zccd` binary cache, `.cif`, or `.cif.gz` file.
/// Caller owns the returned `ComponentDict` and must call `.deinit()`.
pub fn loadCcdDict(allocator: Allocator, path: []const u8) !zhyd.ccd.ComponentDict {
    const raw = try zhyd.run.readFile(allocator, path);
    defer allocator.free(raw);
    return zhyd.ccd_binary.loadDict(allocator, raw);
}

/// Run the full PDBFixer + zhyd + PoseBusters pipeline on raw PDB or mmCIF text.
/// Returns the repaired `zhyd.model.Model` and detailed `FixReport`.
pub fn fixBuffer(
    allocator: Allocator,
    raw: []const u8,
    is_pdb: bool,
    cfg: FixConfig,
) !FixResult {
    return fixBufferWithIo(allocator, null, raw, is_pdb, cfg);
}

/// Same as `fixBuffer`, supplying `io` so `--loop-engine zfold` can invoke `zfold --inpaint`.
pub fn fixBufferWithIo(
    allocator: Allocator,
    io_opt: ?std.Io,
    raw: []const u8,
    is_pdb: bool,
    cfg: FixConfig,
) !FixResult {
    var report = FixReport{ .allocator = allocator };
    errdefer report.deinit();

    // 1. Parse structure + SEQRES/MODRES metadata using zhyd's battle-tested parsers
    var parsed_model: zhyd.model.Model = undefined;
    var meta: seqres.FileMetadata = undefined;
    var inline_dict: ?zhyd.ccd.ComponentDict = null;
    defer if (inline_dict) |*d| d.deinit();
    if (is_pdb) {
        var pr = try zhyd.pdb.parseAll(allocator, raw, .{ .specific = cfg.model_num });
        defer {
            pr.header_records.deinit(allocator);
            for (pr.entries.items) |*me| me.records.deinit(allocator);
            pr.entries.deinit(allocator);
        }
        if (pr.entries.items.len == 0) return error.NoModelFound;
        parsed_model = pr.entries.items[0].model;
        for (pr.entries.items[1..]) |*me| me.model.deinit();
        meta = try seqres.parsePdbMetadata(allocator, raw);
    } else {
        var doc = try zhyd.cif.readString(allocator, raw);
        defer doc.deinit();
        if (doc.blocks.items.len == 0) return error.EmptyCifFile;
        const blk = &doc.blocks.items[0];
        meta = try seqres.parseCifMetadata(allocator, blk);
        inline_dict = try zhyd.mmcif.parseInlineComponents(allocator, blk);
        var entries = try zhyd.mmcif.parseModelsFromBlock(allocator, blk, .{ .specific = cfg.model_num });
        defer entries.deinit(allocator);
        if (entries.items.len == 0) return error.NoModelFound;
        parsed_model = entries.items[0].model;
        for (entries.items[1..]) |*me| me.deinit();
    }
    defer parsed_model.deinit();
    defer meta.deinit();

    // Strip any pre-existing hydrogens when rebuilding hydrogens cleanly via zhyd
    if (cfg.add_hydrogens) {
        _ = parsed_model.stripHydrogens();
    }

    // 2. Lift into mutable WorkRes list with altloc resolution & chain filtering
    var work: std.ArrayListUnmanaged(WorkRes) = .empty;
    defer {
        for (work.items) |*wr| wr.deinit(allocator);
        work.deinit(allocator);
    }

    var removed_chains = std.StringHashMap(void).init(allocator);
    defer removed_chains.deinit();

    for (parsed_model.residues.items) |res| {
        const ch = if (res.chain_idx < parsed_model.chains.items.len) &parsed_model.chains.items[res.chain_idx] else null;
        const raw_cid = if (ch) |c| (if (c.authSlice().len > 0) c.authSlice() else c.labelSlice()) else "A";
        const cid = if (raw_cid.len == 0) "A" else raw_cid;

        // Chain filters
        if (cfg.keep_chains.len > 0) {
            var keep = false;
            for (cfg.keep_chains) |kc| {
                if (std.mem.eql(u8, kc, cid)) {
                    keep = true;
                    break;
                }
            }
            if (!keep) {
                try removed_chains.put(cid, {});
                continue;
            }
        }
        if (cfg.remove_chains.len > 0) {
            var drop = false;
            for (cfg.remove_chains) |rc| {
                if (std.mem.eql(u8, rc, cid)) {
                    drop = true;
                    break;
                }
            }
            if (drop) {
                try removed_chains.put(cid, {});
                continue;
            }
        }

        var wr = WorkRes{
            .seq_id = res.auth_seq_id,
            .ins_code = if (res.ins_code == 0) ' ' else res.ins_code,
            .is_chain_break_before = res.is_chain_break_before,
            .entity_type = res.entity_type,
        };
        errdefer wr.deinit(allocator);
        wr.setComp(res.compIdSlice());
        wr.setChain(cid);

        // Resolve alternate conformations per atom name: pick highest occupancy, tie-break ' ' or 'A'
        const ratoms = parsed_model.residueAtoms(res);
        for (ratoms) |a_in| {
            var a = a_in;
            if (wr.findAtom(a.nameSlice())) |existing_idx| {
                const ex = wr.atoms.items[existing_idx];
                const better = (a.occupancy > ex.occupancy + 1e-4) or
                    (@abs(a.occupancy - ex.occupancy) <= 1e-4 and (a.altloc == ' ' or a.altloc == 'A') and ex.altloc != ' ' and ex.altloc != 'A');
                if (better) {
                    a.altloc = ' ';
                    wr.atoms.items[existing_idx] = a;
                }
                report.n_altlocs_removed += 1;
            } else {
                a.altloc = ' ';
                try wr.atoms.append(allocator, a);
                try wr.is_new.append(allocator, false);
            }
        }
        if (wr.atoms.items.len > 0) try work.append(allocator, wr) else wr.deinit(allocator);
    }
    report.n_chains_removed = @intCast(removed_chains.count());

    // 3. Replace nonstandard residues (MSE->MET, SEP->SER, TPO->THR, PTR->TYR, etc.)
    if (cfg.replace_nonstandard) {
        for (work.items) |*wr| {
            const cur_comp = wr.compSlice();
            if (templates.lookupTemplate(cur_comp) != null) continue;
            // Check MODRES before static lookupSubstitution so file-specific parent mappings win
            const std_name = meta.findModResStd(wr.chainSlice(), wr.seq_id, cur_comp) orelse
                templates.lookupSubstitution(cur_comp) orelse continue;
            const tmpl = templates.lookupTemplate(std_name) orelse continue;

            // Special atom renames (e.g. MSE SE -> MET SD)
            if (std.mem.eql(u8, cur_comp, "MSE") and std.mem.eql(u8, std_name, "MET")) {
                for (wr.atoms.items) |*a| {
                    if (std.mem.eql(u8, a.nameSlice(), "SE")) {
                        a.setName("SD");
                        a.element_type = .S;
                    }
                }
            }

            // Keep only atoms belonging to the standard template (plus OXT); drop modification atoms (e.g. PO3 on SEP/TPO/PTR)
            var kept_a: std.ArrayListUnmanaged(zhyd.model.Atom) = .empty;
            errdefer kept_a.deinit(allocator);
            var kept_n: std.ArrayListUnmanaged(bool) = .empty;
            errdefer kept_n.deinit(allocator);
            for (wr.atoms.items, wr.is_new.items) |a, is_n| {
                const an = a.nameSlice();
                var in_tmpl = std.mem.eql(u8, an, "OXT");
                if (!in_tmpl) {
                    for (tmpl.atoms) |ta| {
                        if (std.mem.eql(u8, ta.name, an)) {
                            in_tmpl = true;
                            break;
                        }
                    }
                }
                if (in_tmpl) {
                    try kept_a.append(allocator, a);
                    try kept_n.append(allocator, is_n);
                }
            }
            wr.atoms.deinit(allocator);
            wr.is_new.deinit(allocator);
            wr.atoms = kept_a;
            wr.is_new = kept_n;
            wr.setComp(std_name);
            wr.entity_type = .polymer;
            report.n_nonstandard_replaced += 1;
        }
    }

    // 4. Filter heterogens & waters
    if (cfg.heterogens != .all) {
        var wi: usize = 0;
        while (wi < work.items.len) {
            const comp = work.items[wi].compSlice();
            const is_std = (templates.lookupTemplate(comp) != null);
            const keep = is_std or switch (cfg.heterogens) {
                .all => true,
                .water => templates.isWater(comp),
                .ligands => !templates.isBufferOrSolvent(comp),
                .none => false,
            };
            if (!keep) {
                work.items[wi].deinit(allocator);
                _ = work.orderedRemove(wi);
                report.n_heterogens_removed += 1;
            } else {
                wi += 1;
            }
        }
    }

    // 5. Apply user point mutations (strict validation; keeps protein backbone or nucleic sugar-phosphate)
    for (cfg.mutations) |mut| {
        const tmpl = templates.lookupTemplate(mut.new_comp) orelse return error.InvalidMutationResidue;
        var matched = false;
        for (work.items) |*wr| {
            if (std.mem.eql(u8, wr.chainSlice(), mut.chain_id) and wr.seq_id == mut.res_seq) {
                var kept_a: std.ArrayListUnmanaged(zhyd.model.Atom) = .empty;
                errdefer kept_a.deinit(allocator);
                var kept_n: std.ArrayListUnmanaged(bool) = .empty;
                errdefer kept_n.deinit(allocator);
                for (wr.atoms.items, wr.is_new.items) |a, is_n| {
                    const an = a.nameSlice();
                    const keep_atom = if (tmpl.is_protein)
                        (std.mem.eql(u8, an, "N") or std.mem.eql(u8, an, "CA") or
                            std.mem.eql(u8, an, "C") or std.mem.eql(u8, an, "O") or
                            std.mem.eql(u8, an, "OXT") or
                            (!std.mem.eql(u8, tmpl.comp_id, "GLY") and std.mem.eql(u8, an, "CB")))
                    else
                        (std.mem.eql(u8, an, "P") or std.mem.eql(u8, an, "OP1") or
                            std.mem.eql(u8, an, "OP2") or std.mem.eql(u8, an, "O5'") or
                            std.mem.eql(u8, an, "C5'") or std.mem.eql(u8, an, "C4'") or
                            std.mem.eql(u8, an, "O4'") or std.mem.eql(u8, an, "C3'") or
                            std.mem.eql(u8, an, "O3'") or std.mem.eql(u8, an, "C2'") or
                            std.mem.eql(u8, an, "O2'") or std.mem.eql(u8, an, "C1'"));
                    if (keep_atom) {
                        try kept_a.append(allocator, a);
                        try kept_n.append(allocator, is_n);
                    }
                }
                wr.atoms.deinit(allocator);
                wr.is_new.deinit(allocator);
                wr.atoms = kept_a;
                wr.is_new = kept_n;
                wr.setComp(tmpl.comp_id);
                report.n_mutations_applied += 1;
                matched = true;
                break;
            }
        }
        if (!matched) return error.MutationTargetNotFound;
    }

    // 6. Detect & build missing loops from SEQRES / _entity_poly_seq (geometric or neural zfold --inpaint)
    if (cfg.add_missing_residues and meta.sequences.len > 0) {
        if (cfg.loop_engine == .zfold) {
            const io = io_opt orelse return error.MissingIoForZfold;
            try inpaintLoopsWithZfold(allocator, io, &work, &meta, cfg, &report);
            // Fall back to geometric builder for any nucleic chains with missing loops
            if (hasNucleicChainMissingLoops(allocator, work.items, &meta, cfg)) {
                try buildMissingLoops(allocator, &work, &meta, cfg, &report);
            }
        } else {
            try buildMissingLoops(allocator, &work, &meta, cfg, &report);
        }
    }

    // 7. Detect & rebuild missing heavy atoms + terminal OXT (Kabsch + chi1 clash-free rotamer sweep)
    if (cfg.add_missing_atoms) {
        try addMissingHeavyAtoms(allocator, &work, cfg, &report);
    }

    // 7b. Relax any newly synthesized atoms locally with frozen original experimental atoms
    if (hasMovableAtoms(work.items)) {
        try relaxWorkModel(allocator, work.items);
    }

    // 8. Rebuild clean `zhyd.model.Model` from `work` and detect disulfide bonds (SG-SG <= 2.5 A)
    var out_model = try buildZhydModel(allocator, work.items);
    errdefer out_model.deinit();

    var ss_list: std.ArrayListUnmanaged(writer.DisulfideBond) = .empty;
    errdefer ss_list.deinit(allocator);
    // Greedy unique disulfide pairing (shortest SG-SG first in [1.5, 2.5] A; skip metal-coordinated CYS)
    {
        const CysSg = struct { res_idx: usize, atom_idx: u32, pos: geom.Vec3, used: bool = false };
        var cys_sgs: std.ArrayListUnmanaged(CysSg) = .empty;
        defer cys_sgs.deinit(allocator);
        // Collect metal atom positions to avoid falsely pairing zinc-finger / iron-sulfur cysteines
        var metals: std.ArrayListUnmanaged(geom.Vec3) = .empty;
        defer metals.deinit(allocator);
        for (out_model.atoms.items) |a| {
            if (a.element_type.info().flags.metallic) {
                try metals.append(allocator, .{ a.pos.x, a.pos.y, a.pos.z });
            }
        }
        for (out_model.residues.items, 0..) |res, ri| {
            if (std.mem.eql(u8, res.compIdSlice(), "CYS")) {
                if (out_model.findAtomInResidue(res, "SG")) |ai| {
                    const p = out_model.atoms.items[ai].pos;
                    const pos = geom.Vec3{ p.x, p.y, p.z };
                    var metal_coord = false;
                    for (metals.items) |mp| {
                        if (geom.dist(pos, mp) <= 2.8) {
                            metal_coord = true;
                            break;
                        }
                    }
                    if (!metal_coord) {
                        try cys_sgs.append(allocator, .{ .res_idx = ri, .atom_idx = ai, .pos = pos });
                    }
                }
            }
        }
        const Cand = struct { i: usize, j: usize, d: f64 };
        var cands: std.ArrayListUnmanaged(Cand) = .empty;
        defer cands.deinit(allocator);
        for (0..cys_sgs.items.len) |i| {
            for (i + 1..cys_sgs.items.len) |j| {
                const d = geom.dist(cys_sgs.items[i].pos, cys_sgs.items[j].pos);
                if (d >= 1.5 and d <= 2.5) {
                    try cands.append(allocator, .{ .i = i, .j = j, .d = d });
                }
            }
        }
        std.mem.sort(Cand, cands.items, {}, struct {
            fn lt(_: void, a: Cand, b: Cand) bool {
                return a.d < b.d;
            }
        }.lt);
        for (cands.items) |c| {
            if (cys_sgs.items[c.i].used or cys_sgs.items[c.j].used) continue;
            cys_sgs.items[c.i].used = true;
            cys_sgs.items[c.j].used = true;
            const ra = out_model.residues.items[cys_sgs.items[c.i].res_idx];
            const rb = out_model.residues.items[cys_sgs.items[c.j].res_idx];
            var sb = writer.DisulfideBond{
                .seq_a = ra.auth_seq_id,
                .seq_b = rb.auth_seq_id,
                .dist = @floatCast(c.d),
            };
            const ca = out_model.chains.items[ra.chain_idx].authSlice();
            const cb = out_model.chains.items[rb.chain_idx].authSlice();
            @memcpy(sb.chain_a[0..@min(ca.len, 4)], ca[0..@min(ca.len, 4)]);
            sb.chain_a_len = @intCast(@min(ca.len, 4));
            @memcpy(sb.chain_b[0..@min(cb.len, 4)], cb[0..@min(cb.len, 4)]);
            sb.chain_b_len = @intCast(@min(cb.len, 4));
            try ss_list.append(allocator, sb);
            // Add explicit disulfide bond AND mark bonded_inter_residue so zhyd leaves SG unprotonated!
            out_model.atoms.items[cys_sgs.items[c.i].atom_idx].flags.bonded_inter_residue = true;
            out_model.atoms.items[cys_sgs.items[c.j].atom_idx].flags.bonded_inter_residue = true;
            try out_model.bonds.append(allocator, .{
                .atom_1 = cys_sgs.items[c.i].atom_idx,
                .atom_2 = cys_sgs.items[c.j].atom_idx,
                .order = .single,
                .source = .struct_conn,
            });
        }
    }
    report.n_disulfides = @intCast(ss_list.items.len);
    report.disulfides = try ss_list.toOwnedSlice(allocator);

    // 9. Add & optimize hydrogens at target pH directly via `zhyd` (in-memory!)
    if (cfg.add_hydrogens) {
        var owned_ccd: ?zhyd.ccd.ComponentDict = null;
        defer if (owned_ccd) |*d| d.deinit();
        const ccd_ptr: ?*const zhyd.ccd.ComponentDict = if (cfg.ccd_dict) |d|
            d
        else if (cfg.ccd_path) |path| blk: {
            owned_ccd = try loadCcdDict(allocator, path);
            break :blk &owned_ccd.?;
        } else null;
        const inline_ptr: ?*const zhyd.ccd.ComponentDict = if (inline_dict) |*d| d else null;

        if (ccd_ptr != null or inline_ptr != null) {
            zhyd.mmcif.flagLeavingAtoms(&out_model, inline_ptr, ccd_ptr);
        }

        var ph_overrides: ?zhyd.place.ProtonationOverrides = null;
        defer if (ph_overrides) |*ov| ov.deinit();

        if (cfg.use_pka) {
            zhyd.place.applyChemistryWithConfig(&out_model, .{});
            var pred = if (comptime @import("build_options").propka)
                try zhyd.pka_propka.predict(allocator, &out_model, .{})
            else
                try zhyd.pka_empirical.predict(allocator, &out_model, .{});
            defer pred.deinit();
            ph_overrides = try zhyd.ph_states.fromPrediction(allocator, &out_model, &pred, cfg.ph, null);
        }
        const ov_ptr: ?*const zhyd.place.ProtonationOverrides = if (ph_overrides) |*ov| ov else null;
        zhyd.place.applyChemistryWithConfig(&out_model, .{ .protonation = ov_ptr });

        const place_res = try zhyd.place.addHydrogensWithConfig(&out_model, ccd_ptr, inline_ptr, .{
            .water = .{ .enabled = cfg.add_water_hydrogens },
            .protonation = ov_ptr,
        });
        report.n_hydrogens_added = place_res.n_placed;
        report.n_distance_derived = place_res.n_distance_derived;

        if (cfg.optimize_hydrogens) {
            const gen = try zhyd.optimize.generateMovers(
                allocator,
                &out_model,
                !cfg.flip_asn_gln_his,
                ccd_ptr,
                inline_ptr,
                ov_ptr,
                .neutron,
            );
            var movers = gen.movers;
            defer {
                for (0..movers.len) |i| movers[i].deinit();
                allocator.free(movers);
            }
            report.n_movers_optimized = @intCast(movers.len);
            if (movers.len > 0) {
                _ = try zhyd.optimize.optimizer.optimize(allocator, movers, &out_model, .{ .n_threads = cfg.opt_threads });
            }
        }

        // Remove absent tautomeric hydrogens deactivated by zhyd optimizer (e.g. inactive HIS HD1/HE2 sentinels)
        if (out_model.original_atom_count < out_model.atoms.items.len) {
            var write_idx: usize = out_model.original_atom_count;
            var read_idx: usize = out_model.original_atom_count;
            while (read_idx < out_model.atoms.items.len) : (read_idx += 1) {
                const a = out_model.atoms.items[read_idx];
                if (!zhyd.optimize.mover.isAbsentH(a)) {
                    out_model.atoms.items[write_idx] = a;
                    write_idx += 1;
                }
            }
            out_model.atoms.items.len = write_idx;
            report.n_hydrogens_added = @intCast(write_idx - out_model.original_atom_count);
        }
    }

    // 10. Optional PoseBusters validation on retained HETATM ligands (run before solvation; rigid box shift preserves all distances)
    if (cfg.validate_poses) {
        report.pose_reports = try posebusters.validateModelLigands(allocator, &out_model);
    }

    // 11. Optional periodic TIP3P water box + charge-neutralizing physiological ion placement
    if (cfg.add_solvent) {
        report.solvent = try solvent.addSolvent(allocator, &out_model, cfg.solvent_cfg);
    }

    report.n_final_chains = @intCast(out_model.chains.items.len);
    report.n_final_residues = @intCast(out_model.residues.items.len);
    report.n_final_atoms = @intCast(out_model.atoms.items.len);
    return .{ .model = out_model, .report = report };
}

fn hasMovableAtoms(work: []const WorkRes) bool {
    for (work) |*wr| {
        for (wr.is_new.items) |m| if (m) return true;
    }
    return false;
}

fn zfoldModelSupportsLigands(model: []const u8) bool {
    return std.ascii.eqlIgnoreCase(model, "boltz2") or
        std.ascii.eqlIgnoreCase(model, "af3") or
        std.ascii.eqlIgnoreCase(model, "alphafold3") or
        std.ascii.eqlIgnoreCase(model, "esmfold2") or
        std.ascii.eqlIgnoreCase(model, "protenix2") or
        std.ascii.eqlIgnoreCase(model, "px2") or
        std.ascii.eqlIgnoreCase(model, "chai1") or
        std.ascii.eqlIgnoreCase(model, "bioemu2");
}

fn atomTypeElemSym(t: zhyd.element.AtomType, atom_name: []const u8) []const u8 {
    return switch (t) {
        .C, .Car, .C_eq_O => "C",
        .N, .Nacc => "N",
        .O => "O",
        .S => "S",
        .P => "P",
        .F => "F",
        .Cl => "CL",
        .Br => "BR",
        .I => "I",
        .Se => "SE",
        .B => "B",
        .Si => "SI",
        .Li => "LI",
        .Na => "NA",
        .Mg => "MG",
        .K => "K",
        .Ca => "CA",
        .Mn => "MN",
        .Fe => "FE",
        .Co => "CO",
        .Ni => "NI",
        .Cu => "CU",
        .Zn => "ZN",
        .As => "AS",
        .Rb => "RB",
        .Sr => "SR",
        .Mo => "MO",
        .Ag => "AG",
        .Cd => "CD",
        .Sn => "SN",
        .Cs => "CS",
        .Ba => "BA",
        .W => "W",
        .Pt => "PT",
        .Au => "AU",
        .Hg => "HG",
        .Pb => "PB",
        .U => "U",
        else => if (atom_name.len > 0) atom_name[0..1] else "C",
    };
}

/// Write a self-contained CCD `.cif` file from a retained HETATM ligand's 3D heavy atoms
/// (perceiving covalent bonds from `zchem` covalent radii) so `zfold --inpaint --ccd` can
/// perform Holo (ligand-aware) loop completion without external CCD dictionaries!
fn writeTempLigandCcd(io: std.Io, path: []const u8, wr: *const WorkRes) !void {
    const file = try std.Io.Dir.cwd().createFile(io, path, .{});
    defer file.close(io);
    var buf: [32 * 1024]u8 = undefined;
    var fw = file.writerStreaming(io, &buf);
    const w = &fw.interface;
    const comp = wr.compSlice();
    try w.print(
        \\data_{s}
        \\_chem_comp.id {s}
        \\_chem_comp.type NON-POLYMER
        \\#
        \\loop_
        \\_chem_comp_atom.comp_id
        \\_chem_comp_atom.atom_id
        \\_chem_comp_atom.type_symbol
        \\_chem_comp_atom.charge
        \\_chem_comp_atom.model_Cartn_x
        \\_chem_comp_atom.model_Cartn_y
        \\_chem_comp_atom.model_Cartn_z
        \\
    , .{ comp, comp });

    var heavy_idx_buf: [256]usize = undefined;
    var n_heavy: usize = 0;
    for (wr.atoms.items, 0..) |a, ai| {
        if (a.is_hydrogen or n_heavy >= heavy_idx_buf.len) continue;
        heavy_idx_buf[n_heavy] = ai;
        n_heavy += 1;
        const an = a.nameSlice();
        const sym = atomTypeElemSym(a.element_type, an);
        if (std.mem.indexOfScalar(u8, an, '\'') != null) {
            try w.print("{s} \"{s}\" {s} 0 {d:.3} {d:.3} {d:.3}\n", .{ comp, an, sym, a.pos.x, a.pos.y, a.pos.z });
        } else {
            try w.print("{s} {s} {s} 0 {d:.3} {d:.3} {d:.3}\n", .{ comp, an, sym, a.pos.x, a.pos.y, a.pos.z });
        }
    }
    try w.writeAll("#\n");

    // Perceive covalent bonds via zchem covalent radii (d <= 1.25 * (rcov_i + rcov_j))
    var wrote_bond_hdr = false;
    for (0..n_heavy) |i| {
        const ai = wr.atoms.items[heavy_idx_buf[i]];
        const zi = posebusters.atomTypeToAtomicNum(ai.element_type);
        const ri: f64 = if (zi > 0 and zi <= zchem.element.max_atomic_num) @as(f64, zchem.element.get(zi).rcov) else 0.77;
        for (i + 1..n_heavy) |j| {
            const aj = wr.atoms.items[heavy_idx_buf[j]];
            const zj = posebusters.atomTypeToAtomicNum(aj.element_type);
            const rj: f64 = if (zj > 0 and zj <= zchem.element.max_atomic_num) @as(f64, zchem.element.get(zj).rcov) else 0.77;
            const d = geom.dist(.{ ai.pos.x, ai.pos.y, ai.pos.z }, .{ aj.pos.x, aj.pos.y, aj.pos.z });
            if (d >= 0.4 and d <= 1.25 * (ri + rj)) {
                if (!wrote_bond_hdr) {
                    try w.writeAll(
                        \\loop_
                        \\_chem_comp_bond.comp_id
                        \\_chem_comp_bond.atom_id_1
                        \\_chem_comp_bond.atom_id_2
                        \\_chem_comp_bond.value_order
                        \\
                    );
                    wrote_bond_hdr = true;
                }
                const n1 = ai.nameSlice();
                const n2 = aj.nameSlice();
                if (std.mem.indexOfScalar(u8, n1, '\'') != null or std.mem.indexOfScalar(u8, n2, '\'') != null) {
                    try w.print("{s} \"{s}\" \"{s}\" SING\n", .{ comp, n1, n2 });
                } else {
                    try w.print("{s} {s} {s} SING\n", .{ comp, n1, n2 });
                }
            }
        }
    }
    if (wrote_bond_hdr) try w.writeAll("#\n");
    try w.flush();
}

var inpaint_tmp_counter = std.atomic.Value(u64).init(1);

fn resolveZfoldBinary(io: std.Io, override: ?[]const u8) []const u8 {
    if (override) |p| return p;
    const candidates = [_][]const u8{
        "../zfold/zig-out/bin/zfold",
        "./zig-out/bin/zfold",
    };
    for (candidates) |cand| {
        if (std.Io.Dir.cwd().access(io, cand, .{})) |_| {
            return cand;
        } else |_| {}
    }
    return "zfold";
}

/// Neural loop completion bridge: detects missing protein loops from `SEQRES`/`_entity_poly_seq`,
/// delegates full-atom diffusion inpainting to `zfold --inpaint` (PATCHR++ TCD + LRD + junction relax),
/// and merges the rebuilt loops + smooth boundary junctions back into `work` with all retained
/// experimental HETATM ligands, cofactors, metals, nucleic acids, and waters preserved untouched.
fn inpaintLoopsWithZfold(
    allocator: Allocator,
    io: std.Io,
    work: *std.ArrayListUnmanaged(WorkRes),
    meta: *const seqres.FileMetadata,
    cfg: FixConfig,
    report: *FixReport,
) !void {
    const ChainPlan = struct {
        cseq: *const seqres.ChainSeq,
        cid: []const u8,
        poly_idx: []usize,
        spans: []seqres.MissingSpan,
        seq_lo: usize,
        seq_hi: usize,
        obs_to_seq: []?usize, // for each obs_k in 0..poly_idx.len, corresponding sq_i in cseq
        has_qualifying: bool,

        fn deinit(self: *@This(), alloc: Allocator) void {
            alloc.free(self.poly_idx);
            alloc.free(self.spans);
            alloc.free(self.obs_to_seq);
        }
    };

    var plans: std.ArrayListUnmanaged(ChainPlan) = .empty;
    defer {
        for (plans.items) |*p| p.deinit(allocator);
        plans.deinit(allocator);
    }

    var any_qualifying = false;
    for (meta.sequences) |*cseq| {
        const cid = cseq.chainSlice();
        var poly_idx_l: std.ArrayListUnmanaged(usize) = .empty;
        errdefer poly_idx_l.deinit(allocator);
        var obs_names: std.ArrayListUnmanaged([]const u8) = .empty;
        defer obs_names.deinit(allocator);

        for (work.items, 0..) |*wr, wi| {
            if (std.mem.eql(u8, wr.chainSlice(), cid)) {
                if (templates.lookupTemplate(wr.compSlice())) |tmpl| {
                    if (tmpl.is_protein) {
                        try poly_idx_l.append(allocator, wi);
                        try obs_names.append(allocator, wr.compSlice());
                    }
                }
            }
        }
        if (poly_idx_l.items.len == 0) {
            poly_idx_l.deinit(allocator);
            continue;
        }

        const spans = try seqres.findMissingSpans(allocator, cseq, obs_names.items);
        errdefer allocator.free(spans);

        var has_q = false;
        for (spans) |sp| {
            if (sp.is_terminal and cfg.skip_terminal_loops) continue;
            const ll = sp.seq_end - sp.seq_start;
            if (ll > 0 and ll <= cfg.max_loop_len) {
                has_q = true;
                break;
            }
        }
        if (has_q) any_qualifying = true;

        var seq_lo: usize = 0;
        var seq_hi: usize = cseq.residues.len;
        if (cfg.skip_terminal_loops and spans.len > 0) {
            if (spans[0].is_terminal and spans[0].seq_start == 0) {
                seq_lo = spans[0].seq_end;
            }
            const last_sp = spans[spans.len - 1];
            if (last_sp.is_terminal and last_sp.seq_end == cseq.residues.len) {
                seq_hi = last_sp.seq_start;
            }
        }
        if (seq_lo >= seq_hi) {
            poly_idx_l.deinit(allocator);
            allocator.free(spans);
            continue;
        }

        // Reconstruct obs_k -> seq index mapping from spans
        const obs_to_seq = try allocator.alloc(?usize, poly_idx_l.items.len);
        errdefer allocator.free(obs_to_seq);
        @memset(obs_to_seq, null);
        {
            var cur_seq: usize = 0;
            var cur_obs: usize = 0;
            for (spans) |sp| {
                const seg_seq = sp.seq_start - cur_seq;
                const seg_obs = if (sp.insert_before >= cur_obs) sp.insert_before - cur_obs else 0;
                const n_m = @min(seg_seq, seg_obs);
                for (0..n_m) |k| {
                    if (cur_obs + k < obs_to_seq.len) obs_to_seq[cur_obs + k] = cur_seq + k;
                }
                cur_seq = sp.seq_end;
                cur_obs = sp.insert_before;
            }
            const tail_seq = cseq.residues.len - cur_seq;
            const tail_obs = if (obs_to_seq.len >= cur_obs) obs_to_seq.len - cur_obs else 0;
            const n_m = @min(tail_seq, tail_obs);
            for (0..n_m) |k| {
                if (cur_obs + k < obs_to_seq.len) obs_to_seq[cur_obs + k] = cur_seq + k;
            }
        }

        try plans.append(allocator, .{
            .cseq = cseq,
            .cid = cid,
            .poly_idx = try poly_idx_l.toOwnedSlice(allocator),
            .spans = spans,
            .seq_lo = seq_lo,
            .seq_hi = seq_hi,
            .obs_to_seq = obs_to_seq,
            .has_qualifying = has_q,
        });
    }

    if (!any_qualifying or plans.items.len == 0) return;
    if (plans.items.len > 26) {
        // Fallback to geometric loop builder for >26 chain complexes
        try buildMissingLoops(allocator, work, meta, cfg, report);
        return;
    }

    // Build colon-separated target 1-letter sequence string & temporary protein-only template model
    var seq_buf: std.ArrayListUnmanaged(u8) = .empty;
    defer seq_buf.deinit(allocator);

    var tmpl_work: std.ArrayListUnmanaged(WorkRes) = .empty;
    defer {
        for (tmpl_work.items) |*tw| tw.deinit(allocator);
        tmpl_work.deinit(allocator);
    }

    for (plans.items, 0..) |p, pi| {
        if (pi > 0) try seq_buf.append(allocator, ':');
        for (p.seq_lo..p.seq_hi) |sq_i| {
            const raw_nm = p.cseq.resSlice(sq_i);
            const norm = templates.lookupSubstitution(raw_nm) orelse raw_nm;
            const aa1: u8 = if (templates.lookupTemplate(norm)) |t| t.code1 else 'A';
            try seq_buf.append(allocator, aa1);
        }
        const tmp_cid_ch: [1]u8 = .{@as(u8, 'A') + @as(u8, @intCast(pi))};
        for (p.poly_idx) |wi| {
            const src = &work.items[wi];
            var copy = WorkRes{
                .seq_id = src.seq_id,
                .ins_code = src.ins_code,
                .entity_type = .polymer,
            };
            errdefer copy.deinit(allocator);
            copy.setComp(src.compSlice());
            copy.setChain(&tmp_cid_ch);
            for (src.atoms.items) |a| {
                if (!a.is_hydrogen) {
                    try copy.atoms.append(allocator, a);
                    try copy.is_new.append(allocator, false);
                }
            }
            try tmpl_work.append(allocator, copy);
        }
    }

    const seq_id_tmp = inpaint_tmp_counter.fetchAdd(1, .monotonic);
    const proc_tag: u64 = @intFromPtr(work.items.ptr) ^ @as(u64, @truncate(@as(u96, @bitCast(std.Io.Clock.real.now(io).nanoseconds))));
    const tmp_base: []const u8 = if (comptime @import("builtin").os.tag == .windows) "." else "/tmp";
    const nonce: u64 = @as(u64, @truncate(@as(u96, @bitCast(std.Io.Clock.awake.now(io).nanoseconds)))) & 0xffffff;
    const tmp_in = try std.fmt.allocPrint(allocator, "{s}/zfixer_inpaint_{x}_{d}_{x}_in.cif", .{ tmp_base, proc_tag & 0xffff_ffff, seq_id_tmp, nonce });
    defer allocator.free(tmp_in);
    const tmp_out = try std.fmt.allocPrint(allocator, "{s}/zfixer_inpaint_{x}_{d}_{x}_out.cif", .{ tmp_base, proc_tag & 0xffff_ffff, seq_id_tmp, nonce });
    defer allocator.free(tmp_out);
    defer {
        std.Io.Dir.cwd().deleteFile(io, tmp_in) catch {};
        std.Io.Dir.cwd().deleteFile(io, tmp_out) catch {};
    }

    // Holo ligand conditioning: when running a ligand-capable zfold model, export up to 4 retained
    // non-water/non-buffer HETATM ligands (>= 4 heavy atoms) into both `tmpl_work` (pinned at crystal
    // pocket coords) and temp CCD `.cif` files passed via `--ccd`, preventing loop-ligand clashes!
    var holo_ccd_paths: std.ArrayListUnmanaged([]u8) = .empty;
    defer {
        for (holo_ccd_paths.items) |hp| {
            std.Io.Dir.cwd().deleteFile(io, hp) catch {};
            allocator.free(hp);
        }
        holo_ccd_paths.deinit(allocator);
    }
    if (zfoldModelSupportsLigands(cfg.zfold_model)) {
        for (work.items) |*wr| {
            if (holo_ccd_paths.items.len >= 4) break;
            if (plans.items.len + holo_ccd_paths.items.len >= 26) break;
            const comp = wr.compSlice();
            if (templates.lookupTemplate(comp) != null) continue;
            if (templates.isBufferOrSolvent(comp)) continue;
            var n_hvy: usize = 0;
            for (wr.atoms.items) |a| {
                if (!a.is_hydrogen) n_hvy += 1;
            }
            if (n_hvy < 4 or n_hvy > 200) continue;

            const lig_idx = holo_ccd_paths.items.len;
            const lig_path = try std.fmt.allocPrint(allocator, "{s}/zfixer_inpaint_{x}_{d}_{x}_lig_{d}.cif", .{ tmp_base, proc_tag & 0xffff_ffff, seq_id_tmp, nonce, lig_idx });
            errdefer allocator.free(lig_path);
            writeTempLigandCcd(io, lig_path, wr) catch {
                allocator.free(lig_path);
                continue;
            };
            try holo_ccd_paths.append(allocator, lig_path);

            const lig_cid_ch: [1]u8 = .{@as(u8, 'A') + @as(u8, @intCast(plans.items.len + lig_idx))};
            var lcopy = WorkRes{
                .seq_id = 1,
                .entity_type = .non_polymer,
            };
            errdefer lcopy.deinit(allocator);
            lcopy.setComp(comp);
            lcopy.setChain(&lig_cid_ch);
            for (wr.atoms.items) |a| {
                if (!a.is_hydrogen) {
                    try lcopy.atoms.append(allocator, a);
                    try lcopy.is_new.append(allocator, false);
                }
            }
            try tmpl_work.append(allocator, lcopy);
        }
    }

    {
        var tmpl_mdl = try buildZhydModel(allocator, tmpl_work.items);
        defer tmpl_mdl.deinit();
        try writer.writeStructure(io, tmp_in, &tmpl_mdl, &.{}, .{});
    }

    const zfold_exe = resolveZfoldBinary(io, cfg.zfold_bin);
    var argv: std.ArrayListUnmanaged([]const u8) = .empty;
    defer argv.deinit(allocator);
    try argv.appendSlice(allocator, &.{
        zfold_exe,
        "--model",
        cfg.zfold_model,
        "--quant",
        cfg.zfold_quant,
        "--device",
        cfg.zfold_device,
        "--sequence",
        seq_buf.items,
        "--inpaint",
        tmp_in,
        "-o",
        tmp_out,
    });
    for (holo_ccd_paths.items) |hp| {
        try argv.appendSlice(allocator, &.{ "--ccd", hp });
    }
    var threads_buf: [16]u8 = undefined;
    if (cfg.zfold_threads) |th| {
        const t_str = try std.fmt.bufPrint(&threads_buf, "{d}", .{th});
        try argv.appendSlice(allocator, &.{ "--threads", t_str });
    }
    var steps_buf: [16]u8 = undefined;
    if (cfg.zfold_steps) |st| {
        const s_str = try std.fmt.bufPrint(&steps_buf, "{d}", .{st});
        try argv.appendSlice(allocator, &.{ "--steps", s_str });
    }
    if (cfg.quiet) {
        try argv.append(allocator, "--quiet");
    }

    if (!cfg.quiet) {
        if (holo_ccd_paths.items.len > 0) {
            std.debug.print("  [zfold-inpaint] Invoking {s} (--model {s} --quant {s} --device {s}, holo={d} ligand(s)) for neural loop completion...\n", .{
                zfold_exe, cfg.zfold_model, cfg.zfold_quant, cfg.zfold_device, holo_ccd_paths.items.len,
            });
        } else {
            std.debug.print("  [zfold-inpaint] Invoking {s} (--model {s} --quant {s} --device {s}) for neural loop completion...\n", .{
                zfold_exe, cfg.zfold_model, cfg.zfold_quant, cfg.zfold_device,
            });
        }
    }
    report.n_holo_ligands_conditioned = @intCast(holo_ccd_paths.items.len);

    const proc = try std.process.run(allocator, io, .{ .argv = argv.items });
    defer allocator.free(proc.stdout);
    defer allocator.free(proc.stderr);

    const ok = switch (proc.term) {
        .exited => |code| code == 0,
        else => false,
    };
    if (!ok) {
        if (!cfg.quiet and proc.stderr.len > 0) {
            std.debug.print("{s}\n", .{proc.stderr});
        }
        return error.ZfoldInpaintFailed;
    }

    // Parse zfold inpainted output mmCIF
    const out_raw = try zhyd.run.readFile(allocator, tmp_out);
    defer allocator.free(out_raw);
    var doc = try zhyd.cif.readString(allocator, out_raw);
    defer doc.deinit();
    if (doc.blocks.items.len == 0) return error.EmptyZfoldOutput;
    var z_entries = try zhyd.mmcif.parseModelsFromBlock(allocator, &doc.blocks.items[0], .{ .specific = 1 });
    defer z_entries.deinit(allocator);
    if (z_entries.items.len == 0) return error.EmptyZfoldOutput;
    var z_mdl = z_entries.items[0].model;
    defer z_mdl.deinit();
    for (z_entries.items[1..]) |*me| me.deinit();

    // Helper: fetch slice of z_mdl residues belonging to plan index `pi` (chain 'A' + pi)
    const getZChain = struct {
        fn find(mdl: *const zhyd.model.Model, pi: usize) ?[]const zhyd.model.Residue {
            const want: [1]u8 = .{@as(u8, 'A') + @as(u8, @intCast(pi % 26))};
            for (mdl.chains.items) |ch| {
                const cid = if (ch.authSlice().len > 0) ch.authSlice() else ch.labelSlice();
                if (std.mem.eql(u8, cid, &want)) {
                    return mdl.residues.items[ch.residue_start..ch.residue_end];
                }
            }
            if (pi < mdl.chains.items.len) {
                const ch = mdl.chains.items[pi];
                return mdl.residues.items[ch.residue_start..ch.residue_end];
            }
            return null;
        }
    }.find;

    // 1. Update observed residues on rebuilt chains with PATCHR++ boundary coordinates + any missing sidechain heavy atoms
    for (plans.items, 0..) |p, pi| {
        if (!p.has_qualifying) continue;
        const z_res_list = getZChain(&z_mdl, pi) orelse continue;

        for (p.poly_idx, 0..) |wi, obs_k| {
            const sq_i = p.obs_to_seq[obs_k] orelse continue;
            if (sq_i < p.seq_lo or sq_i >= p.seq_hi) continue;
            const zi = sq_i - p.seq_lo;
            if (zi >= z_res_list.len) continue;
            const z_res = z_res_list[zi];
            const z_atoms = z_mdl.residueAtoms(z_res);
            const wr = &work.items[wi];
            // Verify comp_id matches before overwriting coordinates or copying atoms
            if (!std.mem.eql(u8, z_res.compIdSlice(), wr.compSlice())) continue;

            for (z_atoms) |za| {
                if (za.is_hydrogen) continue;
                if (wr.findAtom(za.nameSlice())) |existing_i| {
                    // Core atoms were pinned to 0.0000 A by PATCHR++; ±3 junction atoms carry LRD + relax refinement
                    wr.atoms.items[existing_i].pos = za.pos;
                } else {
                    // Missing sidechain heavy atom predicted directly by neural diffusion!
                    var a_new = za;
                    a_new.occupancy = 1.0;
                    try wr.atoms.append(allocator, a_new);
                    try wr.is_new.append(allocator, false);
                    report.n_missing_heavy_atoms_added += 1;
                }
            }
        }
    }

    // 2. Single-pass rebuild of `work` inserting all missing loop residues from `z_mdl` cleanly
    var new_work: std.ArrayListUnmanaged(WorkRes) = .empty;
    errdefer {
        for (new_work.items) |*nw| nw.deinit(allocator);
        new_work.deinit(allocator);
    }

    const buildFromZRes = struct {
        fn make(
            alloc: Allocator,
            mdl: *const zhyd.model.Model,
            z_res: zhyd.model.Residue,
            cid: []const u8,
            seq_id: i32,
        ) !WorkRes {
            var nr = WorkRes{
                .seq_id = seq_id,
                .entity_type = .polymer,
            };
            errdefer nr.deinit(alloc);
            nr.setComp(z_res.compIdSlice());
            nr.setChain(cid);
            for (mdl.residueAtoms(z_res)) |za| {
                if (za.is_hydrogen) continue;
                var a = za;
                a.occupancy = 1.0;
                try nr.atoms.append(alloc, a);
                try nr.is_new.append(alloc, false);
            }
            return nr;
        }
    }.make;

    for (work.items, 0..) |*wr_ptr, wi| {
        // Check if any qualifying span inserts right BEFORE `wi`
        for (plans.items, 0..) |p, pi| {
            if (!p.has_qualifying) continue;
            const z_res_list = getZChain(&z_mdl, pi) orelse continue;
            for (p.spans) |sp| {
                if (sp.is_terminal and cfg.skip_terminal_loops) continue;
                const ll = sp.seq_end - sp.seq_start;
                if (ll == 0 or ll > cfg.max_loop_len) continue;
                if (sp.insert_before < p.poly_idx.len and p.poly_idx[sp.insert_before] == wi) {
                    const base_seq: i32 = if (sp.insert_before > 0)
                        work.items[p.poly_idx[sp.insert_before - 1]].seq_id + 1
                    else
                        work.items[wi].seq_id - @as(i32, @intCast(ll));

                    for (sp.seq_start..sp.seq_end, 0..) |sq_i, k| {
                        if (sq_i < p.seq_lo or sq_i >= p.seq_hi) continue;
                        const zi = sq_i - p.seq_lo;
                        if (zi >= z_res_list.len) continue;
                        var nr = try buildFromZRes(allocator, &z_mdl, z_res_list[zi], p.cid, base_seq + @as(i32, @intCast(k)));
                        errdefer nr.deinit(allocator);
                        try new_work.append(allocator, nr);
                        report.n_missing_residues_added += 1;
                    }
                    report.n_missing_loops_built += 1;
                }
            }
        }

        // Move existing residue into `new_work` and clear source slot to prevent double-free on OOM!
        const moved_wr = wr_ptr.*;
        wr_ptr.* = .{};
        try new_work.append(allocator, moved_wr);

        // Check if any qualifying C-terminal span inserts right AFTER `wi`
        for (plans.items, 0..) |p, pi| {
            if (!p.has_qualifying) continue;
            const z_res_list = getZChain(&z_mdl, pi) orelse continue;
            if (p.poly_idx.len == 0 or p.poly_idx[p.poly_idx.len - 1] != wi) continue;
            for (p.spans) |sp| {
                if (sp.is_terminal and cfg.skip_terminal_loops) continue;
                const ll = sp.seq_end - sp.seq_start;
                if (ll == 0 or ll > cfg.max_loop_len) continue;
                if (sp.insert_before >= p.poly_idx.len) {
                    const base_seq = new_work.items[new_work.items.len - 1].seq_id + 1;
                    for (sp.seq_start..sp.seq_end, 0..) |sq_i, k| {
                        if (sq_i < p.seq_lo or sq_i >= p.seq_hi) continue;
                        const zi = sq_i - p.seq_lo;
                        if (zi >= z_res_list.len) continue;
                        var nr = try buildFromZRes(allocator, &z_mdl, z_res_list[zi], p.cid, base_seq + @as(i32, @intCast(k)));
                        errdefer nr.deinit(allocator);
                        try new_work.append(allocator, nr);
                        report.n_missing_residues_added += 1;
                    }
                    report.n_missing_loops_built += 1;
                }
            }
        }
    }

    // Transfer ownership cleanly (items were moved by value into new_work)
    work.deinit(allocator);
    work.* = new_work;
    report.used_zfold_inpaint = true;
}

/// Fallback: if `inpaintLoopsWithZfold` encounters nucleic chains with missing loops, run geometric builder on them.
fn hasNucleicChainMissingLoops(
    allocator: Allocator,
    work: []const WorkRes,
    meta: *const seqres.FileMetadata,
    cfg: FixConfig,
) bool {
    for (meta.sequences) |*cseq| {
        const cid = cseq.chainSlice();
        var is_nuc = false;
        var obs: std.ArrayListUnmanaged([]const u8) = .empty;
        defer obs.deinit(allocator);
        for (work) |*wr| {
            if (std.mem.eql(u8, wr.chainSlice(), cid)) {
                if (templates.lookupTemplate(wr.compSlice())) |t| {
                    if (t.is_nucleic) {
                        is_nuc = true;
                        obs.append(allocator, wr.compSlice()) catch return false;
                    }
                }
            }
        }
        if (!is_nuc or obs.items.len == 0) continue;
        const sps = seqres.findMissingSpans(allocator, cseq, obs.items) catch continue;
        defer allocator.free(sps);
        for (sps) |sp| {
            if (sp.is_terminal and cfg.skip_terminal_loops) continue;
            if (sp.seq_end > sp.seq_start and sp.seq_end - sp.seq_start <= cfg.max_loop_len) return true;
        }
    }
    return false;
}

fn buildMissingLoops(
    allocator: Allocator,
    work: *std.ArrayListUnmanaged(WorkRes),
    meta: *const seqres.FileMetadata,
    cfg: FixConfig,
    report: *FixReport,
) !void {
    // Collect all heavy-atom positions for unoccupied direction calculation
    var all_pts: std.ArrayListUnmanaged(geom.Vec3) = .empty;
    defer all_pts.deinit(allocator);
    for (work.items) |*wr| {
        for (wr.atoms.items) |a| {
            if (!a.is_hydrogen) try all_pts.append(allocator, .{ a.pos.x, a.pos.y, a.pos.z });
        }
    }

    for (meta.sequences) |*cseq| {
        const cid = cseq.chainSlice();
        // Gather indices in `work` belonging to this polymer chain
        var poly_idx: std.ArrayListUnmanaged(usize) = .empty;
        defer poly_idx.deinit(allocator);
        var obs_names: std.ArrayListUnmanaged([]const u8) = .empty;
        defer obs_names.deinit(allocator);

        for (work.items, 0..) |*wr, wi| {
            if (std.mem.eql(u8, wr.chainSlice(), cid) and templates.lookupTemplate(wr.compSlice()) != null) {
                try poly_idx.append(allocator, wi);
                try obs_names.append(allocator, wr.compSlice());
            }
        }
        if (poly_idx.items.len == 0) continue;

        const spans = try seqres.findMissingSpans(allocator, cseq, obs_names.items);
        defer allocator.free(spans);
        if (spans.len == 0) continue;

        // Insert from back to front so earlier work indices stay valid
        var si: usize = spans.len;
        while (si > 0) {
            si -= 1;
            const sp = spans[si];
            if (sp.is_terminal and cfg.skip_terminal_loops) continue;
            const loop_len = sp.seq_end - sp.seq_start;
            if (loop_len == 0 or loop_len > cfg.max_loop_len) continue;
            // Strip stale C-terminal OXT if extending past the previous C-terminus
            if (sp.insert_before == poly_idx.items.len and !cfg.skip_terminal_loops and poly_idx.items.len > 0) {
                const last_wr = &work.items[poly_idx.items[poly_idx.items.len - 1]];
                if (last_wr.findAtom("OXT")) |oxt_i| {
                    _ = last_wr.atoms.orderedRemove(oxt_i);
                    _ = last_wr.is_new.orderedRemove(oxt_i);
                }
            }

            // Handle N/C-terminal tails via geometric extrapolation when skip_terminal_loops == false
            if (sp.insert_before == 0 or sp.insert_before >= poly_idx.items.len) {
                if (sp.insert_before == 0) {
                    const anchor_wi = poly_idx.items[0];
                    const anchor_res = &work.items[anchor_wi];
                    const anchor_tmpl = templates.lookupTemplate(anchor_res.compSlice()) orelse continue;
                    const is_nuc_chain = anchor_tmpl.is_nucleic;
                    const a_idx = if (is_nuc_chain)
                        anchor_res.findAtom("P") orelse anchor_res.findAtom("O5'") orelse anchor_res.findAtom("C5'") orelse continue
                    else
                        anchor_res.findAtom("N") orelse anchor_res.findAtom("CA") orelse continue;
                    const p_anchor = geom.Vec3{
                        anchor_res.atoms.items[a_idx].pos.x,
                        anchor_res.atoms.items[a_idx].pos.y,
                        anchor_res.atoms.items[a_idx].pos.z,
                    };
                    const dir = geom.findUnoccupiedDirection(p_anchor, all_pts.items);
                    const perp = geom.unit(geom.cross(dir, if (@abs(dir[2]) < 0.9) geom.Vec3{ 0, 0, 1 } else geom.Vec3{ 1, 0, 0 }));
                    const step_sp: f64 = if (is_nuc_chain) 5.9 else 3.8;
                    const base_seq = anchor_res.seq_id - @as(i32, @intCast(loop_len));
                    var insert_at = anchor_wi;
                    for (sp.seq_start..sp.seq_end, 0..) |sq_i, k| {
                        const raw_name = cseq.resSlice(sq_i);
                        const resolved = templates.lookupSubstitution(raw_name) orelse raw_name;
                        const tmpl = templates.lookupTemplate(resolved) orelse continue;
                        const dist_back = @as(f64, @floatFromInt(loop_len - k)) * step_sp;
                        const center_pos = geom.add(p_anchor, geom.scale(dir, dist_back));
                        const rt: geom.RigidTransform = if (tmpl.is_protein) blk: {
                            const n_pos = geom.add(center_pos, geom.scale(dir, 1.25));
                            const c_pos = geom.add(center_pos, geom.scale(dir, -1.25));
                            const o_pos = geom.add(c_pos, geom.scale(perp, if (k % 2 == 0) 1.23 else -1.23));
                            const src_bb = [4]geom.Vec3{ tmpl.atoms[0].pos, tmpl.atoms[1].pos, tmpl.atoms[2].pos, tmpl.atoms[3].pos };
                            const dst_bb = [4]geom.Vec3{ n_pos, center_pos, c_pos, o_pos };
                            break :blk geom.kabschRt(&src_bb, &dst_bb);
                        } else blk: {
                            const p_t = geom.add(center_pos, geom.scale(dir, 2.6));
                            const c4_t = geom.add(center_pos, geom.scale(perp, 1.5));
                            const o3_t = geom.add(center_pos, geom.scale(dir, -2.2));
                            const src_na = [3]geom.Vec3{ tmpl.atoms[0].pos, tmpl.atoms[5].pos, tmpl.atoms[8].pos };
                            const dst_na = [3]geom.Vec3{ p_t, c4_t, o3_t };
                            break :blk geom.kabschRt(&src_na, &dst_na);
                        };
                        var new_res = WorkRes{
                            .seq_id = base_seq + @as(i32, @intCast(k)),
                            .entity_type = .polymer,
                        };
                        errdefer new_res.deinit(allocator);
                        new_res.setComp(tmpl.comp_id);
                        new_res.setChain(cid);
                        for (tmpl.atoms) |ta| {
                            const pos = rt.apply(ta.pos);
                            var atom = zhyd.model.Atom{
                                .pos = .{ .x = @floatCast(pos[0]), .y = @floatCast(pos[1]), .z = @floatCast(pos[2]) },
                                .element_type = atomicNumToAtomType(ta.element),
                                .occupancy = 1.0,
                                .b_factor = 30.0,
                            };
                            atom.setName(ta.name);
                            try new_res.atoms.append(allocator, atom);
                            try new_res.is_new.append(allocator, true);
                        }
                        try work.insert(allocator, insert_at, new_res);
                        insert_at += 1;
                        report.n_missing_residues_added += 1;
                    }
                    report.n_missing_loops_built += 1;
                } else {
                    const anchor_wi = poly_idx.items[poly_idx.items.len - 1];
                    const anchor_res = &work.items[anchor_wi];
                    const anchor_tmpl = templates.lookupTemplate(anchor_res.compSlice()) orelse continue;
                    const is_nuc_chain = anchor_tmpl.is_nucleic;
                    const a_idx = if (is_nuc_chain)
                        anchor_res.findAtom("O3'") orelse anchor_res.findAtom("C3'") orelse anchor_res.findAtom("C4'") orelse continue
                    else
                        anchor_res.findAtom("C") orelse anchor_res.findAtom("CA") orelse continue;
                    const p_anchor = geom.Vec3{
                        anchor_res.atoms.items[a_idx].pos.x,
                        anchor_res.atoms.items[a_idx].pos.y,
                        anchor_res.atoms.items[a_idx].pos.z,
                    };
                    const dir = geom.findUnoccupiedDirection(p_anchor, all_pts.items);
                    const perp = geom.unit(geom.cross(dir, if (@abs(dir[2]) < 0.9) geom.Vec3{ 0, 0, 1 } else geom.Vec3{ 1, 0, 0 }));
                    const step_sp: f64 = if (is_nuc_chain) 5.9 else 3.8;
                    const base_seq = anchor_res.seq_id + 1;
                    var insert_at = anchor_wi + 1;
                    for (sp.seq_start..sp.seq_end, 0..) |sq_i, k| {
                        const raw_name = cseq.resSlice(sq_i);
                        const resolved = templates.lookupSubstitution(raw_name) orelse raw_name;
                        const tmpl = templates.lookupTemplate(resolved) orelse continue;
                        const dist_fwd = @as(f64, @floatFromInt(k + 1)) * step_sp;
                        const center_pos = geom.add(p_anchor, geom.scale(dir, dist_fwd));
                        const rt: geom.RigidTransform = if (tmpl.is_protein) blk: {
                            const n_pos = geom.add(center_pos, geom.scale(dir, -1.25));
                            const c_pos = geom.add(center_pos, geom.scale(dir, 1.25));
                            const o_pos = geom.add(c_pos, geom.scale(perp, if (k % 2 == 0) 1.23 else -1.23));
                            const src_bb = [4]geom.Vec3{ tmpl.atoms[0].pos, tmpl.atoms[1].pos, tmpl.atoms[2].pos, tmpl.atoms[3].pos };
                            const dst_bb = [4]geom.Vec3{ n_pos, center_pos, c_pos, o_pos };
                            break :blk geom.kabschRt(&src_bb, &dst_bb);
                        } else blk: {
                            const p_t = geom.add(center_pos, geom.scale(dir, -2.6));
                            const c4_t = geom.add(center_pos, geom.scale(perp, 1.5));
                            const o3_t = geom.add(center_pos, geom.scale(dir, 2.2));
                            const src_na = [3]geom.Vec3{ tmpl.atoms[0].pos, tmpl.atoms[5].pos, tmpl.atoms[8].pos };
                            const dst_na = [3]geom.Vec3{ p_t, c4_t, o3_t };
                            break :blk geom.kabschRt(&src_na, &dst_na);
                        };
                        var new_res = WorkRes{
                            .seq_id = base_seq + @as(i32, @intCast(k)),
                            .entity_type = .polymer,
                        };
                        errdefer new_res.deinit(allocator);
                        new_res.setComp(tmpl.comp_id);
                        new_res.setChain(cid);
                        for (tmpl.atoms) |ta| {
                            const pos = rt.apply(ta.pos);
                            var atom = zhyd.model.Atom{
                                .pos = .{ .x = @floatCast(pos[0]), .y = @floatCast(pos[1]), .z = @floatCast(pos[2]) },
                                .element_type = atomicNumToAtomType(ta.element),
                                .occupancy = 1.0,
                                .b_factor = 30.0,
                            };
                            atom.setName(ta.name);
                            try new_res.atoms.append(allocator, atom);
                            try new_res.is_new.append(allocator, true);
                        }
                        try work.insert(allocator, insert_at, new_res);
                        insert_at += 1;
                        report.n_missing_residues_added += 1;
                    }
                    report.n_missing_loops_built += 1;
                }
                continue;
            }

            const prev_wi = poly_idx.items[sp.insert_before - 1];
            const next_wi = poly_idx.items[sp.insert_before];
            const prev_res = &work.items[prev_wi];
            const next_res = &work.items[next_wi];

            const prev_tmpl = templates.lookupTemplate(prev_res.compSlice()) orelse continue;
            const is_nuc_chain = prev_tmpl.is_nucleic;

            const a_start_idx = if (is_nuc_chain)
                prev_res.findAtom("O3'") orelse prev_res.findAtom("C3'") orelse prev_res.findAtom("C4'") orelse continue
            else
                prev_res.findAtom("C") orelse prev_res.findAtom("CA") orelse continue;
            const a_end_idx = if (is_nuc_chain)
                next_res.findAtom("P") orelse next_res.findAtom("C5'") orelse next_res.findAtom("C4'") orelse continue
            else
                next_res.findAtom("N") orelse next_res.findAtom("CA") orelse continue;

            const p_start = geom.Vec3{
                prev_res.atoms.items[a_start_idx].pos.x,
                prev_res.atoms.items[a_start_idx].pos.y,
                prev_res.atoms.items[a_start_idx].pos.z,
            };
            const p_end = geom.Vec3{
                next_res.atoms.items[a_end_idx].pos.x,
                next_res.atoms.items[a_end_idx].pos.y,
                next_res.atoms.items[a_end_idx].pos.z,
            };
            const mid = geom.scale(geom.add(p_start, p_end), 0.5);
            const arch_dir = geom.findUnoccupiedDirection(mid, all_pts.items);
            const chord = geom.dist(p_start, p_end);
            const step_spacing: f64 = if (is_nuc_chain) 5.9 else 3.8;
            const target_arc = @as(f64, @floatFromInt(loop_len + 1)) * step_spacing;
            const arch_h = @sqrt(@max(0.0, (target_arc * target_arc - chord * chord))) * 0.35;

            const base_seq = prev_res.seq_id + 1;
            var insert_at = next_wi;

            for (sp.seq_start..sp.seq_end, 0..) |sq_i, k| {
                const raw_name = cseq.resSlice(sq_i);
                const resolved = templates.lookupSubstitution(raw_name) orelse raw_name;
                const tmpl = templates.lookupTemplate(resolved) orelse continue;

                const frac = @as(f64, @floatFromInt(k + 1)) / @as(f64, @floatFromInt(loop_len + 1));
                const frac_prev = @as(f64, @floatFromInt(k)) / @as(f64, @floatFromInt(loop_len + 1));
                const frac_next = @as(f64, @floatFromInt(k + 2)) / @as(f64, @floatFromInt(loop_len + 1));

                const evalArc = struct {
                    fn at(ps: geom.Vec3, pe: geom.Vec3, dir: geom.Vec3, h: f64, t: f64) geom.Vec3 {
                        const lin = geom.add(geom.scale(ps, 1.0 - t), geom.scale(pe, t));
                        const bump = @sin(std.math.pi * t) * h;
                        return geom.add(lin, geom.scale(dir, bump));
                    }
                }.at;

                const center_pos = evalArc(p_start, p_end, arch_dir, arch_h, frac);
                const p_prev = evalArc(p_start, p_end, arch_dir, arch_h, frac_prev);
                const p_next = evalArc(p_start, p_end, arch_dir, arch_h, frac_next);

                const tang = geom.unit(geom.sub(p_next, p_prev));
                const perp = geom.unit(geom.cross(tang, if (@abs(geom.dot(tang, arch_dir)) < 0.9) arch_dir else geom.Vec3{ 0, 0, 1 }));

                var new_res = WorkRes{
                    .seq_id = base_seq + @as(i32, @intCast(k)),
                    .entity_type = .polymer,
                };
                new_res.setComp(tmpl.comp_id);
                new_res.setChain(cid);

                const rt: geom.RigidTransform = if (tmpl.is_protein) blk: {
                    const n_pos = geom.add(center_pos, geom.scale(tang, -1.25));
                    const c_pos = geom.add(center_pos, geom.scale(tang, 1.25));
                    const o_pos = geom.add(c_pos, geom.scale(perp, if (k % 2 == 0) 1.23 else -1.23));
                    const src_bb = [4]geom.Vec3{ tmpl.atoms[0].pos, tmpl.atoms[1].pos, tmpl.atoms[2].pos, tmpl.atoms[3].pos };
                    const dst_bb = [4]geom.Vec3{ n_pos, center_pos, c_pos, o_pos };
                    break :blk geom.kabschRt(&src_bb, &dst_bb);
                } else blk: {
                    // Nucleic acid backbone fit: P (idx 0) -> C4' (idx 5) -> O3' (idx 8)
                    // Offset C4' perpendicularly by 1.5 A so the 3-point target is non-collinear!
                    const p_t = geom.add(center_pos, geom.scale(tang, -2.6));
                    const c4_t = geom.add(center_pos, geom.scale(perp, 1.5));
                    const o3_t = geom.add(center_pos, geom.scale(tang, 2.2));
                    const src_na = [3]geom.Vec3{ tmpl.atoms[0].pos, tmpl.atoms[5].pos, tmpl.atoms[8].pos };
                    const dst_na = [3]geom.Vec3{ p_t, c4_t, o3_t };
                    break :blk geom.kabschRt(&src_na, &dst_na);
                };

                for (tmpl.atoms) |ta| {
                    const pos = rt.apply(ta.pos);
                    var atom = zhyd.model.Atom{
                        .pos = .{ .x = @floatCast(pos[0]), .y = @floatCast(pos[1]), .z = @floatCast(pos[2]) },
                        .element_type = atomicNumToAtomType(ta.element),
                        .occupancy = 1.0,
                        .b_factor = 30.0,
                    };
                    atom.setName(ta.name);
                    try new_res.atoms.append(allocator, atom);
                    try new_res.is_new.append(allocator, true);
                }
                try work.insert(allocator, insert_at, new_res);
                insert_at += 1;
                report.n_missing_residues_added += 1;
            }
            report.n_missing_loops_built += 1;
        }
    }
}

fn addMissingHeavyAtoms(
    allocator: Allocator,
    work: *std.ArrayListUnmanaged(WorkRes),
    cfg: FixConfig,
    report: *FixReport,
) !void {
    // Pre-collect all existing heavy-atom coordinates for clash-avoiding chi1 rotamer selection
    var env_pts: std.ArrayListUnmanaged(geom.Vec3) = .empty;
    defer env_pts.deinit(allocator);
    for (work.items) |*wr| {
        for (wr.atoms.items) |a| {
            if (!a.is_hydrogen) try env_pts.append(allocator, .{ a.pos.x, a.pos.y, a.pos.z });
        }
    }

    for (work.items, 0..) |*wr, wi| {
        const tmpl = templates.lookupTemplate(wr.compSlice()) orelse continue;

        // Determine if this is the first or last polymer residue in its chain
        const is_first_in_chain = (wi == 0 or
            !std.mem.eql(u8, work.items[wi - 1].chainSlice(), wr.chainSlice()) or
            templates.lookupTemplate(work.items[wi - 1].compSlice()) == null);
        const is_last_in_chain = (wi + 1 >= work.items.len or
            !std.mem.eql(u8, work.items[wi + 1].chainSlice(), wr.chainSlice()) or
            templates.lookupTemplate(work.items[wi + 1].compSlice()) == null);

        // Count missing template heavy atoms (skip 5'-terminal P/OP1/OP2 on first nucleic residue)
        var n_missing: usize = 0;
        for (tmpl.atoms) |ta| {
            if (tmpl.is_nucleic and is_first_in_chain and
                (std.mem.eql(u8, ta.name, "P") or std.mem.eql(u8, ta.name, "OP1") or std.mem.eql(u8, ta.name, "OP2")))
            {
                continue;
            }
            if (wr.findAtom(ta.name) == null) n_missing += 1;
        }

        if (n_missing > 0) {
            // Collect matching anchor pairs between template and existing atoms in this residue
            var src_anchors: std.ArrayListUnmanaged(geom.Vec3) = .empty;
            defer src_anchors.deinit(allocator);
            var dst_anchors: std.ArrayListUnmanaged(geom.Vec3) = .empty;
            defer dst_anchors.deinit(allocator);
            for (tmpl.atoms) |ta| {
                if (wr.findAtom(ta.name)) |ei| {
                    const ea = wr.atoms.items[ei];
                    try src_anchors.append(allocator, ta.pos);
                    try dst_anchors.append(allocator, .{ ea.pos.x, ea.pos.y, ea.pos.z });
                }
            }
            if (src_anchors.items.len > 0) {
                const rt = geom.kabschRt(src_anchors.items, dst_anchors.items);

                // Place missing atoms via Kabsch transform
                var placed_pos: [32]geom.Vec3 = undefined;
                var placed_flag: [32]bool = @splat(false);
                for (tmpl.atoms, 0..) |ta, ti| {
                    if (ti >= 32) break;
                    if (wr.findAtom(ta.name)) |ei| {
                        const ea = wr.atoms.items[ei];
                        placed_pos[ti] = .{ ea.pos.x, ea.pos.y, ea.pos.z };
                    } else {
                        placed_pos[ti] = rt.apply(ta.pos);
                        placed_flag[ti] = true;
                    }
                }

                // Clash-avoiding chi1 rotamer sweep (12 angles x 30 deg) ONLY when ALL chi1+ sidechain atoms are newly built!
                // Partial sweeps would rotate newly placed atoms away from frozen experimental sidechain neighbors and rip bonds.
                if (tmpl.is_protein and tmpl.chi1_a != null and tmpl.chi1_b != null and tmpl.chi1_start < tmpl.atoms.len) {
                    var all_chi_new = true;
                    var any_chi_new = false;
                    for (tmpl.chi1_start..@min(tmpl.atoms.len, 32)) |ti| {
                        if (placed_flag[ti]) {
                            any_chi_new = true;
                        } else {
                            all_chi_new = false;
                        }
                    }
                    if (any_chi_new and all_chi_new) {
                        var ca_pos = placed_pos[1];
                        var cb_pos = placed_pos[4];
                        if (wr.findAtom("CA")) |ai| ca_pos = .{ wr.atoms.items[ai].pos.x, wr.atoms.items[ai].pos.y, wr.atoms.items[ai].pos.z };
                        if (wr.findAtom("CB")) |ai| cb_pos = .{ wr.atoms.items[ai].pos.x, wr.atoms.items[ai].pos.y, wr.atoms.items[ai].pos.z };

                        // Collect nearby environment points (within 9 A of CB, excluding this residue's own atoms)
                        var local_env: std.ArrayListUnmanaged(geom.Vec3) = .empty;
                        defer local_env.deinit(allocator);
                        for (env_pts.items) |ep| {
                            if (geom.distSq(ep, cb_pos) < 81.0) {
                                var is_self = false;
                                for (wr.atoms.items) |sa| {
                                    if (geom.distSq(ep, .{ sa.pos.x, sa.pos.y, sa.pos.z }) < 1e-4) {
                                        is_self = true;
                                        break;
                                    }
                                }
                                if (!is_self) try local_env.append(allocator, ep);
                            }
                        }

                        var best_ang: f64 = 0.0;
                        var best_clash: f64 = std.math.inf(f64);
                        for (0..12) |step| {
                            const ang = @as(f64, @floatFromInt(step)) * (std.math.pi / 6.0);
                            var clash_e: f64 = 0.0;
                            for (tmpl.chi1_start..@min(tmpl.atoms.len, 32)) |ti| {
                                if (!placed_flag[ti]) continue;
                                const rp = geom.rotateAroundAxis(placed_pos[ti], ca_pos, cb_pos, ang);
                                for (local_env.items) |ep| {
                                    const d2 = geom.distSq(rp, ep);
                                    if (d2 < 9.0) {
                                        const pen = 3.0 - @sqrt(d2);
                                        clash_e += pen * pen;
                                    }
                                }
                            }
                            if (clash_e < best_clash) {
                                best_clash = clash_e;
                                best_ang = ang;
                            }
                        }
                        if (best_ang != 0.0) {
                            for (tmpl.chi1_start..@min(tmpl.atoms.len, 32)) |ti| {
                                if (placed_flag[ti]) {
                                    placed_pos[ti] = geom.rotateAroundAxis(placed_pos[ti], ca_pos, cb_pos, best_ang);
                                }
                            }
                        }
                    }
                }

                // Append newly built heavy atoms to WorkRes & env_pts
                for (tmpl.atoms, 0..) |ta, ti| {
                    if (ti >= 32 or !placed_flag[ti]) continue;
                    if (tmpl.is_nucleic and is_first_in_chain and
                        (std.mem.eql(u8, ta.name, "P") or std.mem.eql(u8, ta.name, "OP1") or std.mem.eql(u8, ta.name, "OP2")))
                    {
                        continue;
                    }
                    const p = placed_pos[ti];
                    var atom = zhyd.model.Atom{
                        .pos = .{ .x = @floatCast(p[0]), .y = @floatCast(p[1]), .z = @floatCast(p[2]) },
                        .element_type = atomicNumToAtomType(ta.element),
                        .occupancy = 1.0,
                        .b_factor = 20.0,
                    };
                    atom.setName(ta.name);
                    try wr.atoms.append(allocator, atom);
                    try wr.is_new.append(allocator, true);
                    try env_pts.append(allocator, p);
                    report.n_missing_heavy_atoms_added += 1;
                }
            }
        }

        // Add missing C-terminal OXT on last protein residue of each chain
        if (cfg.add_terminal_oxt and tmpl.is_protein and is_last_in_chain and wr.findAtom("OXT") == null) {
            const ca_i = wr.findAtom("CA");
            const c_i = wr.findAtom("C");
            const o_i = wr.findAtom("O");
            if (ca_i != null and c_i != null and o_i != null) {
                const ca_p = wr.atoms.items[ca_i.?].pos;
                const c_p = wr.atoms.items[c_i.?].pos;
                const o_p = wr.atoms.items[o_i.?].pos;
                const oxt_p = geom.placeTerminalOxt(.{ ca_p.x, ca_p.y, ca_p.z }, .{ c_p.x, c_p.y, c_p.z }, .{ o_p.x, o_p.y, o_p.z });
                var oxt = zhyd.model.Atom{
                    .pos = .{ .x = @floatCast(oxt_p[0]), .y = @floatCast(oxt_p[1]), .z = @floatCast(oxt_p[2]) },
                    .element_type = .O,
                    .occupancy = 1.0,
                    .b_factor = 20.0,
                };
                oxt.setName("OXT");
                try wr.atoms.append(allocator, oxt);
                try wr.is_new.append(allocator, true);
                report.n_oxt_added += 1;
            }
        }
    }
}

fn relaxWorkModel(allocator: Allocator, work: []WorkRes) !void {
    // Flatten coords + movable flags + covalent bond restraints (intra-residue + peptide C-N bonds)
    var total_atoms: usize = 0;
    const res_offsets = try allocator.alloc(usize, work.len);
    defer allocator.free(res_offsets);
    for (work, 0..) |*wr, ri| {
        res_offsets[ri] = total_atoms;
        total_atoms += wr.atoms.items.len;
    }
    if (total_atoms == 0) return;

    const coords = try allocator.alloc(geom.Vec3, total_atoms);
    defer allocator.free(coords);
    const movable = try allocator.alloc(bool, total_atoms);
    defer allocator.free(movable);

    for (work, 0..) |*wr, ri| {
        const off = res_offsets[ri];
        for (wr.atoms.items, wr.is_new.items, 0..) |a, is_n, ai| {
            coords[off + ai] = .{ a.pos.x, a.pos.y, a.pos.z };
            movable[off + ai] = is_n;
        }
    }

    var bonds: std.ArrayListUnmanaged(geom.BondRestraint) = .empty;
    defer bonds.deinit(allocator);

    for (work, 0..) |*wr, ri| {
        const off = res_offsets[ri];
        const tmpl_opt = templates.lookupTemplate(wr.compSlice());
        // Intra-residue covalent & 1,3 restraints from template ideal distances
        if (tmpl_opt) |tmpl| {
            var any_mov = false;
            for (wr.is_new.items) |m| if (m) {
                any_mov = true;
                break;
            };
            if (any_mov) {
                for (0..tmpl.atoms.len) |a| {
                    const ia = wr.findAtom(tmpl.atoms[a].name) orelse continue;
                    for (a + 1..tmpl.atoms.len) |b| {
                        const ib = wr.findAtom(tmpl.atoms[b].name) orelse continue;
                        const d0 = geom.dist(tmpl.atoms[a].pos, tmpl.atoms[b].pos);
                        if (d0 < 2.8) {
                            const k: f64 = if (d0 < 1.95) 200.0 else 60.0; // covalent bond vs 1,3 angle
                            try bonds.append(allocator, .{ .i = off + ia, .j = off + ib, .d0 = d0, .k = k });
                        }
                    }
                }
            }
        }
        // Inter-residue peptide C(i)-N(i+1) & CA(i)-CA(i+1) restraints when either residue has movable atoms
        // Skip across unbuilt chain breaks (is_chain_break_before or distance > 4.5 A) to avoid ripping chains apart!
        if (ri + 1 < work.len and std.mem.eql(u8, wr.chainSlice(), work[ri + 1].chainSlice()) and !work[ri + 1].is_chain_break_before) {
            const c_i = wr.findAtom("C");
            const n_j = work[ri + 1].findAtom("N");
            const ca_i = wr.findAtom("CA");
            const ca_j = work[ri + 1].findAtom("CA");
            if (c_i != null and n_j != null) {
                const gi = off + c_i.?;
                const gj = res_offsets[ri + 1] + n_j.?;
                if ((movable[gi] or movable[gj]) and geom.dist(coords[gi], coords[gj]) <= 4.5) {
                    try bonds.append(allocator, .{ .i = gi, .j = gj, .d0 = 1.329, .k = 250.0 });
                    if (ca_i != null and ca_j != null) {
                        try bonds.append(allocator, .{ .i = off + ca_i.?, .j = res_offsets[ri + 1] + ca_j.?, .d0 = 3.80, .k = 40.0 });
                    }
                }
            }
            // Inter-nucleotide phosphodiester O3'(i)-P(i+1) restraint
            const o3_i = wr.findAtom("O3'");
            const p_j = work[ri + 1].findAtom("P");
            if (o3_i != null and p_j != null) {
                const gi = off + o3_i.?;
                const gj = res_offsets[ri + 1] + p_j.?;
                if ((movable[gi] or movable[gj]) and geom.dist(coords[gi], coords[gj]) <= 4.5) {
                    try bonds.append(allocator, .{ .i = gi, .j = gj, .d0 = 1.607, .k = 220.0 });
                }
            }
        }
    }

    try geom.relaxAddedAtoms(allocator, coords, movable, bonds.items, 120);

    // Copy relaxed positions back strictly for movable atoms (frozen atoms untouched bit-for-bit!)
    for (work, 0..) |*wr, ri| {
        const off = res_offsets[ri];
        for (wr.atoms.items, wr.is_new.items, 0..) |*a, is_n, ai| {
            if (is_n) {
                a.pos.x = @floatCast(coords[off + ai][0]);
                a.pos.y = @floatCast(coords[off + ai][1]);
                a.pos.z = @floatCast(coords[off + ai][2]);
            }
        }
    }
}

fn buildZhydModel(allocator: Allocator, work: []const WorkRes) !zhyd.model.Model {
    var mdl = zhyd.model.Model.init(allocator);
    errdefer mdl.deinit();

    var serial: u32 = 1;
    var prev_is_poly = false;
    for (work) |*wr| {
        const cid = wr.chainSlice();
        const is_poly = (templates.lookupTemplate(wr.compSlice()) != null) or (wr.entity_type == .polymer);
        // Split chain on chain_id change OR polymer <-> non-polymer transition (fixes zhyd termini!)
        const chain_idx: u32 = blk: {
            if (mdl.chains.items.len > 0 and
                std.mem.eql(u8, mdl.chains.items[mdl.chains.items.len - 1].authSlice(), cid) and
                prev_is_poly == is_poly)
            {
                break :blk @intCast(mdl.chains.items.len - 1);
            }
            var ch = zhyd.model.Chain{
                .residue_start = @intCast(mdl.residues.items.len),
                .residue_end = @intCast(mdl.residues.items.len),
            };
            ch.setLabelAsymId(cid);
            ch.setAuthAsymId(cid);
            var eb: [4]u8 = undefined;
            const es = std.fmt.bufPrint(&eb, "{d}", .{mdl.chains.items.len + 1}) catch "1";
            ch.setEntityId(es);
            try mdl.chains.append(allocator, ch);
            break :blk @intCast(mdl.chains.items.len - 1);
        };
        prev_is_poly = is_poly;

        const res_idx: u32 = @intCast(mdl.residues.items.len);
        const atom_start: u32 = @intCast(mdl.atoms.items.len);
        for (wr.atoms.items) |a_in| {
            var a = a_in;
            a.residue_idx = res_idx;
            a.serial = serial;
            serial += 1;
            try mdl.atoms.append(allocator, a);
        }
        const atom_end: u32 = @intCast(mdl.atoms.items.len);

        var res = zhyd.model.Residue{
            .chain_idx = chain_idx,
            .seq_id = wr.seq_id,
            .auth_seq_id = wr.seq_id,
            .ins_code = wr.ins_code,
            .is_chain_break_before = wr.is_chain_break_before,
            .atom_start = atom_start,
            .atom_end = atom_end,
            .entity_type = if (is_poly)
                .polymer
            else if (templates.isWater(wr.compSlice()))
                .water
            else
                .non_polymer,
        };
        res.setCompId(wr.compSlice());
        try mdl.residues.append(allocator, res);
        mdl.chains.items[chain_idx].residue_end = @intCast(mdl.residues.items.len);
    }
    mdl.original_atom_count = @intCast(mdl.atoms.items.len);
    return mdl;
}

test "fixBuffer repairs MSE, missing sidechain atoms, missing OXT, altlocs, missing loop, and adds zhyd hydrogens" {
    const allocator = std.testing.allocator;
    // Synthetic 5-residue peptide with:
    //  - SEQRES: ALA MSE GLY LYS ASP (5 residues)
    //  - Residue 1 (ALA): altloc A/B on CB
    //  - Residue 2 (MSE): selenomethionine with SE atom (must become MET with SD!)
    //  - Residue 3 (GLY): MISSING internal loop residue!
    //  - Residue 4 (LYS): missing sidechain atoms CG, CD, CE, NZ!
    //  - Residue 5 (ASP): missing OD1, OD2 and C-terminal OXT!
    //  - Extra HOH water to test removal
    const pdb =
        \\SEQRES   1 A    5  ALA MSE GLY LYS ASP
        \\ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 10.00           N
        \\ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 10.00           C
        \\ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00 10.00           C
        \\ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00 10.00           O
        \\ATOM      5  CB AALA A   1       1.986  -0.771  -1.209  0.70 10.00           C
        \\ATOM      6  CB BALA A   1       1.986  -0.771   1.209  0.30 10.00           C
        \\HETATM    7  N   MSE A   2       3.330   1.520   0.000  1.00 10.00           N
        \\HETATM    8  CA  MSE A   2       4.020   2.800   0.000  1.00 10.00           C
        \\HETATM    9  C   MSE A   2       5.530   2.600   0.000  1.00 10.00           C
        \\HETATM   10  O   MSE A   2       6.050   1.480   0.000  1.00 10.00           O
        \\HETATM   11  CB  MSE A   2       3.600   3.600   1.230  1.00 10.00           C
        \\HETATM   12  CG  MSE A   2       4.200   5.000   1.300  1.00 10.00           C
        \\HETATM   13  SE  MSE A   2       3.700   5.900   2.800  1.00 10.00          SE
        \\HETATM   14  CE  MSE A   2       4.600   7.400   2.500  1.00 10.00           C
        \\ATOM     15  N   LYS A   4       8.500   2.600   0.000  1.00 10.00           N
        \\ATOM     16  CA  LYS A   4       9.950   2.600   0.000  1.00 10.00           C
        \\ATOM     17  C   LYS A   4      10.500   4.020   0.000  1.00 10.00           C
        \\ATOM     18  O   LYS A   4       9.750   4.990   0.000  1.00 10.00           O
        \\ATOM     19  CB  LYS A   4      10.480   1.830  -1.210  1.00 10.00           C
        \\ATOM     20  N   ASP A   5      11.820   4.120   0.000  1.00 10.00           N
        \\ATOM     21  CA  ASP A   5      12.510   5.400   0.000  1.00 10.00           C
        \\ATOM     22  C   ASP A   5      14.020   5.200   0.000  1.00 10.00           C
        \\ATOM     23  O   ASP A   5      14.540   4.080   0.000  1.00 10.00           O
        \\ATOM     24  CB  ASP A   5      12.100   6.200   1.230  1.00 10.00           C
        \\ATOM     25  CG  ASP A   5      12.700   7.600   1.300  1.00 10.00           C
        \\HETATM   26  O   HOH A 101      20.000  20.000  20.000  1.00 20.00           O
        \\END
        \\
    ;

    var res = try fixBuffer(allocator, pdb, true, .{
        .heterogens = .none,
        .ph = 7.4,
    });
    defer res.model.deinit();
    defer res.report.deinit();

    try std.testing.expectEqual(@as(u32, 1), res.report.n_altlocs_removed);
    try std.testing.expectEqual(@as(u32, 1), res.report.n_nonstandard_replaced);
    try std.testing.expectEqual(@as(u32, 1), res.report.n_heterogens_removed);
    try std.testing.expectEqual(@as(u32, 1), res.report.n_missing_loops_built);
    try std.testing.expectEqual(@as(u32, 1), res.report.n_missing_residues_added);
    try std.testing.expectEqual(@as(u32, 6), res.report.n_missing_heavy_atoms_added); // LYS(CG,CD,CE,NZ)=4 + ASP(OD1,OD2)=2
    try std.testing.expectEqual(@as(u32, 1), res.report.n_oxt_added);
    try std.testing.expectEqual(@as(u32, 5), res.report.n_final_residues);
    try std.testing.expect(res.report.n_hydrogens_added >= 25); // full protonated 5-mer!
    try std.testing.expectEqualStrings("MET", res.model.residues.items[1].compIdSlice());
    try std.testing.expect(res.model.findAtomInResidue(res.model.residues.items[1], "SD") != null);
    try std.testing.expectEqualStrings("GLY", res.model.residues.items[2].compIdSlice());
    try std.testing.expect(res.model.findAtomInResidue(res.model.residues.items[3], "NZ") != null);
    try std.testing.expect(res.model.findAtomInResidue(res.model.residues.items[4], "OXT") != null);
}

test "fixBuffer rebuilds missing internal DNA nucleotide loop with valid phosphodiester bond" {
    const allocator = std.testing.allocator;
    const dna_pdb =
        \\SEQRES   1 A    3   DA  DG  DC
        \\ATOM      1  O5'  DA A   1       0.000   0.000   0.000  1.00 10.00           O
        \\ATOM      2  C5'  DA A   1       1.400   0.000   0.000  1.00 10.00           C
        \\ATOM      3  C4'  DA A   1       2.000   1.400   0.000  1.00 10.00           C
        \\ATOM      4  C3'  DA A   1       3.500   1.400   0.000  1.00 10.00           C
        \\ATOM      5  O3'  DA A   1       4.200   2.600   0.000  1.00 10.00           O
        \\ATOM      6  P    DC A   3      12.000   2.600   0.000  1.00 10.00           P
        \\ATOM      7  O5'  DC A   3      13.400   2.600   0.000  1.00 10.00           O
        \\ATOM      8  C5'  DC A   3      14.000   4.000   0.000  1.00 10.00           C
        \\ATOM      9  C4'  DC A   3      15.500   4.000   0.000  1.00 10.00           C
        \\ATOM     10  C3'  DC A   3      16.200   5.200   0.000  1.00 10.00           C
        \\ATOM     11  O3'  DC A   3      17.600   5.200   0.000  1.00 10.00           O
        \\END
        \\
    ;
    var res = try fixBuffer(allocator, dna_pdb, true, .{
        .add_hydrogens = false,
    });
    defer res.model.deinit();
    defer res.report.deinit();

    try std.testing.expectEqual(@as(u32, 1), res.report.n_missing_loops_built);
    try std.testing.expectEqual(@as(u32, 1), res.report.n_missing_residues_added);
    try std.testing.expectEqual(@as(u32, 3), res.report.n_final_residues);
    try std.testing.expectEqualStrings("DG", res.model.residues.items[1].compIdSlice());
    try std.testing.expect(res.model.findAtomInResidue(res.model.residues.items[1], "P") != null);
    try std.testing.expect(res.model.findAtomInResidue(res.model.residues.items[1], "O3'") != null);
}

test "fixBuffer places CCD-backed ligand hydrogens alongside protein hydrogens (ccd_dict vs null)" {
    const allocator = std.testing.allocator;

    // Minimal protein residue (ALA) + small-molecule ligand (EOH, ethanol: C2H6O -> 6 H)
    // plus an acetic-acid ligand (ACY: CH3COOH -> deprotonated CH3COO- -> 3 H via CCD).
    const holo_pdb =
        \\ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 10.00           N
        \\ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 10.00           C
        \\ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00 10.00           C
        \\ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00 10.00           O
        \\ATOM      5  CB  ALA A   1       1.986  -0.771  -1.209  1.00 10.00           C
        \\HETATM    6  C1  EOH B 101      10.000   0.000   0.000  1.00 15.00           C
        \\HETATM    7  C2  EOH B 101      11.520   0.000   0.000  1.00 15.00           C
        \\HETATM    8  O   EOH B 101      12.010   1.340   0.000  1.00 15.00           O
        \\HETATM    9  CH3 ACY B 102      20.000   0.000   0.000  1.00 15.00           C
        \\HETATM   10  C   ACY B 102      21.500   0.000   0.000  1.00 15.00           C
        \\HETATM   11  O   ACY B 102      22.120   1.090   0.000  1.00 15.00           O
        \\HETATM   12  OXT ACY B 102      22.120  -1.090   0.000  1.00 15.00           O
        \\END
        \\
    ;

    const mini_ccd =
        \\data_EOH
        \\_chem_comp.id EOH
        \\_chem_comp.type NON-POLYMER
        \\loop_
        \\_chem_comp_atom.atom_id
        \\_chem_comp_atom.type_symbol
        \\_chem_comp_atom.charge
        \\_chem_comp_atom.pdbx_leaving_atom_flag
        \\C1  C 0 N
        \\C2  C 0 N
        \\O   O 0 N
        \\H11 H 0 N
        \\H12 H 0 N
        \\H13 H 0 N
        \\H21 H 0 N
        \\H22 H 0 N
        \\HO  H 0 N
        \\loop_
        \\_chem_comp_bond.atom_id_1
        \\_chem_comp_bond.atom_id_2
        \\_chem_comp_bond.value_order
        \\_chem_comp_bond.pdbx_aromatic_flag
        \\C1 C2  SING N
        \\C2 O   SING N
        \\C1 H11 SING N
        \\C1 H12 SING N
        \\C1 H13 SING N
        \\C2 H21 SING N
        \\C2 H22 SING N
        \\O  HO  SING N
        \\data_ACY
        \\_chem_comp.id ACY
        \\_chem_comp.type NON-POLYMER
        \\loop_
        \\_chem_comp_atom.atom_id
        \\_chem_comp_atom.type_symbol
        \\_chem_comp_atom.charge
        \\_chem_comp_atom.pdbx_leaving_atom_flag
        \\C   C 0 N
        \\O   O 0 N
        \\OXT O 0 N
        \\CH3 C 0 N
        \\H1  H 0 N
        \\H2  H 0 N
        \\H3  H 0 N
        \\HXT H 0 N
        \\loop_
        \\_chem_comp_bond.atom_id_1
        \\_chem_comp_bond.atom_id_2
        \\_chem_comp_bond.value_order
        \\_chem_comp_bond.pdbx_aromatic_flag
        \\C   O   DOUB N
        \\C   OXT SING N
        \\C   CH3 SING N
        \\CH3 H1  SING N
        \\CH3 H2  SING N
        \\CH3 H3  SING N
        \\OXT HXT SING N
        \\
    ;

    var ccd_dict = try zhyd.ccd.parseComponentDict(allocator, mini_ccd);
    defer ccd_dict.deinit();

    // 1. With CCD dictionary supplied: exact CCD ligand H placement (zero distance-derived fallback)
    var with_ccd = try fixBuffer(allocator, holo_pdb, true, .{
        .ccd_dict = &ccd_dict,
        .ph = 7.4,
    });
    defer with_ccd.model.deinit();
    defer with_ccd.report.deinit();

    try std.testing.expectEqual(@as(u32, 0), with_ccd.report.n_distance_derived);

    var ala_h: u32 = 0;
    var eoh_h: u32 = 0;
    var acy_h: u32 = 0;
    var saw_eoh_ho = false;
    var saw_acy_h1 = false;
    for (with_ccd.model.atoms.items) |a| {
        if (!a.is_hydrogen) continue;
        const comp = with_ccd.model.residues.items[a.residue_idx].compIdSlice();
        if (std.mem.eql(u8, comp, "ALA")) ala_h += 1;
        if (std.mem.eql(u8, comp, "EOH")) {
            eoh_h += 1;
            if (std.mem.eql(u8, a.nameSlice(), "HO")) saw_eoh_ho = true;
        }
        if (std.mem.eql(u8, comp, "ACY")) {
            acy_h += 1;
            if (std.mem.eql(u8, a.nameSlice(), "H1")) saw_acy_h1 = true;
        }
    }
    try std.testing.expectEqual(@as(u32, 7), ala_h); // N-term NH3+(3) + HA(1) + CB CH3(3) = 7 H
    try std.testing.expectEqual(@as(u32, 6), eoh_h); // EOH = C2H6O -> 6 H
    try std.testing.expectEqual(@as(u32, 3), acy_h); // ACY carboxylate deprotonated -> 3 H (CH3 only)
    try std.testing.expect(saw_eoh_ho);
    try std.testing.expect(saw_acy_h1);

    // Ensure writer & solvent handle ligand hydrogens cleanly
    var cif_buf: std.Io.Writer.Allocating = .init(allocator);
    defer cif_buf.deinit();
    try writer.writeCif(&cif_buf.writer, &with_ccd.model, with_ccd.report.disulfides, .{});
    try std.testing.expect(std.mem.indexOf(u8, cif_buf.written(), "HO") != null);

    const q = solvent.estimateSoluteCharge(&with_ccd.model);
    try std.testing.expectEqual(@as(i32, 0), q); // Zwitterionic ALA (+1 -1 = 0)

    // 2. Without CCD dictionary (null): falls back to distance-based inference for both ligands
    var without_ccd = try fixBuffer(allocator, holo_pdb, true, .{
        .ccd_dict = null,
        .ph = 7.4,
    });
    defer without_ccd.model.deinit();
    defer without_ccd.report.deinit();

    try std.testing.expectEqual(@as(u32, 2), without_ccd.report.n_distance_derived);
}
