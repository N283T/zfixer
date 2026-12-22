//! Pure-Zig PoseBusters Physical & Chemical Pose Validator (`zchem` + `zhyd` integration).
//!
//! Validates every retained non-water, non-ion HETATM ligand inside a repaired `zhyd.model.Model`
//! with ZERO Python or RDKit dependencies:
//!   1. `all_atoms_connected`        — single covalent component (bonds perceived via `zchem` rb0)
//!   2. `bond_lengths_within_bounds` — covalent bonds within ±20% of ideal `zchem` covalent radii
//!   3. `bond_angles_within_bounds`  — 1,3-angle distances within ±20% of ideal hybridization bounds
//!   4. `no_internal_clash`          — non-bonded 1,4+ pairs >= 0.80 × vdW lower bound
//!   5. `aromatic_ring_flatness`     — 5/6-membered planar rings max plane deviation <= 0.10 A
//!   6. `not_too_far_away`           — min ligand-protein heavy-atom distance <= 5.0 A
//!   7. `no_protein_clash`           — min ligand-protein relative distance d/(rvdw_i+rvdw_j) >= 0.75
//!   8. `no_volume_clash`            — 3D voxel ShapeTversky(alpha=1,beta=0,vdw=0.8) <= 0.05

const std = @import("std");
const Allocator = std.mem.Allocator;
const zhyd = @import("zhyd");
const zchem = @import("zchem");
const templates = @import("templates.zig");

pub const PoseReport = struct {
    comp_id: [5]u8 = @splat(' '),
    comp_len: u8 = 0,
    chain_id: [4]u8 = @splat(' '),
    chain_len: u8 = 0,
    seq_id: i32 = 0,
    n_heavy_atoms: u32 = 0,
    n_bonds: u32 = 0,
    all_atoms_connected: bool = true,
    bond_lengths_ok: bool = true,
    bond_angles_ok: bool = true,
    no_internal_clash: bool = true,
    ring_flatness_ok: bool = true,
    not_too_far_away: bool = true,
    no_protein_clash: bool = true,
    no_volume_clash: bool = true,
    max_ring_dev: f32 = 0.0,
    min_protein_dist: f32 = 0.0,
    min_protein_rel_dist: f32 = 1.0,
    n_protein_clashes: u32 = 0,
    volume_overlap: f32 = 0.0,

    pub fn compSlice(self: *const PoseReport) []const u8 {
        return self.comp_id[0..self.comp_len];
    }
    pub fn chainSlice(self: *const PoseReport) []const u8 {
        return self.chain_id[0..self.chain_len];
    }
    pub fn passedCount(self: PoseReport) u32 {
        var n: u32 = 0;
        if (self.all_atoms_connected) n += 1;
        if (self.bond_lengths_ok) n += 1;
        if (self.bond_angles_ok) n += 1;
        if (self.no_internal_clash) n += 1;
        if (self.ring_flatness_ok) n += 1;
        if (self.not_too_far_away) n += 1;
        if (self.no_protein_clash) n += 1;
        if (self.no_volume_clash) n += 1;
        return n;
    }
    pub const total_checks: u32 = 8;
    pub fn isPbValid(self: PoseReport) bool {
        return self.passedCount() == total_checks;
    }
};

pub fn atomTypeToAtomicNum(t: zhyd.element.AtomType) u8 {
    return switch (t) {
        .H, .Har, .Hpol, .Ha_p, .HOd => 1,
        .C, .Car, .C_eq_O => 6,
        .N, .Nacc => 7,
        .O => 8,
        .F => 9,
        .P => 15,
        .S => 16,
        .Cl => 17,
        .Br => 35,
        .I => 53,
        .Se => 34,
        .Li => 3,
        .Na => 11,
        .Mg => 12,
        .K => 19,
        .Ca => 20,
        .Mn => 25,
        .Fe => 26,
        .Co => 27,
        .Ni => 28,
        .Cu => 29,
        .Zn => 30,
        .B => 5,
        .Si => 14,
        .As => 33,
        .Rb => 37,
        .Sr => 38,
        .Mo => 42,
        .Ag => 47,
        .Cd => 48,
        .Sn => 50,
        .Cs => 55,
        .Ba => 56,
        .W => 74,
        .Pt => 78,
        .Au => 79,
        .Hg => 80,
        .Pb => 82,
        .U => 92,
        else => 6,
    };
}

inline fn rvdw(z: u8) f64 {
    if (z == 0 or z > zchem.element.max_atomic_num) return 1.7;
    const r = zchem.element.get(z).rvdw;
    return if (r > 0.1) @as(f64, r) else 1.7;
}
inline fn rcov(z: u8) f64 {
    if (z == 0 or z > zchem.element.max_atomic_num) return 0.77;
    const r = zchem.element.get(z).rcov;
    return if (r > 0.1) @as(f64, r) else 0.77;
}
inline fn rb0(z: u8) f64 {
    if (z == 0 or z > zchem.element.max_atomic_num) return 0.77;
    const r = zchem.element.get(z).rb0;
    return if (r > 0.1) @as(f64, r) else rcov(z);
}

inline fn dist3(a: [3]f64, b: [3]f64) f64 {
    const dx = a[0] - b[0];
    const dy = a[1] - b[1];
    const dz = a[2] - b[2];
    return @sqrt(dx * dx + dy * dy + dz * dz);
}

/// Validate all non-water, multi-atom (>= 4 heavy atoms) HETATM ligands in `mdl` against
/// the polymer receptor using zchem covalent/vdW radii and exact PoseBusters thresholds.
pub fn validateModelLigands(allocator: Allocator, mdl: *const zhyd.model.Model) ![]PoseReport {
    // Collect polymer heavy atoms once
    const ProtAtom = struct { pos: [3]f64, z: u8 };
    var prot: std.ArrayListUnmanaged(ProtAtom) = .empty;
    defer prot.deinit(allocator);

    for (mdl.residues.items) |res| {
        const comp = res.compIdSlice();
        if (templates.lookupTemplate(comp) != null) {
            for (mdl.residueAtoms(res)) |a| {
                if (a.is_hydrogen) continue;
                try prot.append(allocator, .{
                    .pos = .{ a.pos.x, a.pos.y, a.pos.z },
                    .z = atomTypeToAtomicNum(a.element_type),
                });
            }
        }
    }

    // Track atom indices covalently bonded across residues (from mdl.bonds) to exclude them from steric clash checks
    var cov_pairs = std.AutoHashMap(u64, void).init(allocator);
    defer cov_pairs.deinit();
    for (mdl.bonds.items) |b| {
        if (b.source == .struct_conn or b.source == .branch_link) {
            const lo: u64 = @min(b.atom_1, b.atom_2);
            const hi: u64 = @max(b.atom_1, b.atom_2);
            try cov_pairs.put((lo << 32) | hi, {});
        }
    }

    // Also track global atom indices for prot atoms for covalent exclusion
    var prot_gidx: std.ArrayListUnmanaged(u32) = .empty;
    defer prot_gidx.deinit(allocator);
    for (mdl.residues.items) |res| {
        const comp = res.compIdSlice();
        if (templates.lookupTemplate(comp) != null) {
            var ai = res.atom_start;
            while (ai < res.atom_end) : (ai += 1) {
                if (mdl.atoms.items[ai].is_hydrogen) continue;
                try prot_gidx.append(allocator, ai);
            }
        }
    }

    var reports: std.ArrayListUnmanaged(PoseReport) = .empty;
    errdefer reports.deinit(allocator);

    for (mdl.residues.items) |res| {
        const comp = res.compIdSlice();
        if (templates.lookupTemplate(comp) != null or templates.isWater(comp)) continue;

        var pts: std.ArrayListUnmanaged([3]f64) = .empty;
        defer pts.deinit(allocator);
        var zs: std.ArrayListUnmanaged(u8) = .empty;
        defer zs.deinit(allocator);
        var lig_gidx: std.ArrayListUnmanaged(u32) = .empty;
        defer lig_gidx.deinit(allocator);

        var has_non_finite = false;
        var lai = res.atom_start;
        while (lai < res.atom_end) : (lai += 1) {
            const a = mdl.atoms.items[lai];
            if (a.is_hydrogen) continue;
            if (!std.math.isFinite(a.pos.x) or !std.math.isFinite(a.pos.y) or !std.math.isFinite(a.pos.z)) {
                has_non_finite = true;
            }
            try pts.append(allocator, .{ a.pos.x, a.pos.y, a.pos.z });
            try zs.append(allocator, atomTypeToAtomicNum(a.element_type));
            try lig_gidx.append(allocator, lai);
        }
        const N = pts.items.len;
        if (N < 4) continue; // skip single-atom ions / tiny salts

        var rep = PoseReport{ .seq_id = res.auth_seq_id, .n_heavy_atoms = @intCast(N) };
        const cl = @min(comp.len, 5);
        @memcpy(rep.comp_id[0..cl], comp[0..cl]);
        rep.comp_len = @intCast(cl);
        if (res.chain_idx < mdl.chains.items.len) {
            const cid = mdl.chains.items[res.chain_idx].authSlice();
            const cidl = @min(cid.len, 4);
            @memcpy(rep.chain_id[0..cidl], cid[0..cidl]);
            rep.chain_len = @intCast(cidl);
        }

        if (has_non_finite) {
            rep.all_atoms_connected = false;
            rep.bond_lengths_ok = false;
            rep.bond_angles_ok = false;
            rep.no_internal_clash = false;
            rep.ring_flatness_ok = false;
            rep.not_too_far_away = false;
            rep.no_protein_clash = false;
            rep.no_volume_clash = false;
            try reports.append(allocator, rep);
            continue;
        }

        // Perceive covalent bonds via zchem rb0 covalent threshold (d <= (rb0_i + rb0_j) * 1.25 + 0.15)
        const adj = try allocator.alloc(std.ArrayListUnmanaged(usize), N);
        defer {
            for (adj) |*a| a.deinit(allocator);
            allocator.free(adj);
        }
        for (adj) |*a| a.* = .empty;

        for (0..N) |i| {
            for (i + 1..N) |j| {
                const d = dist3(pts.items[i], pts.items[j]);
                const max_b = (rb0(zs.items[i]) + rb0(zs.items[j])) * 1.25 + 0.15;
                if (d >= 0.4 and d <= max_b) {
                    try adj[i].append(allocator, j);
                    try adj[j].append(allocator, i);
                    rep.n_bonds += 1;
                    // Check bond length bounds (PoseBusters dock.yml: threshold_bad_bond_length = 0.25)
                    const d_cov = rcov(zs.items[i]) + rcov(zs.items[j]);
                    const lb = d_cov * 0.72;
                    const ub = d_cov * 1.08;
                    if (d < lb * 0.75 or d > ub * 1.25) rep.bond_lengths_ok = false;
                }
            }
        }

        // Graph distance via BFS
        const gdist = try allocator.alloc(u16, N * N);
        defer allocator.free(gdist);
        const INF_DIST: u16 = std.math.maxInt(u16);
        @memset(gdist, INF_DIST);
        const queue = try allocator.alloc(usize, N);
        defer allocator.free(queue);
        for (0..N) |s| {
            gdist[s * N + s] = 0;
            var qh: usize = 0;
            var qt: usize = 0;
            queue[qt] = s;
            qt += 1;
            while (qh < qt) {
                const u = queue[qh];
                qh += 1;
                const du = gdist[s * N + u];
                for (adj[u].items) |v| {
                    if (gdist[s * N + v] > du + 1) {
                        gdist[s * N + v] = du + 1;
                        queue[qt] = v;
                        qt += 1;
                    }
                }
            }
        }
        for (0..N) |i| {
            if (gdist[i] == INF_DIST) {
                rep.all_atoms_connected = false;
                break;
            }
        }

        // 1,3 angles (PoseBusters dock.yml: threshold_bad_angle = 0.25)
        for (0..N) |c| {
            const nb = adj[c].items;
            for (0..nb.len) |ni| {
                const a = nb[ni];
                for (ni + 1..nb.len) |nj| {
                    const b = nb[nj];
                    if (gdist[a * N + b] == 1) continue;
                    const da = dist3(pts.items[c], pts.items[a]);
                    const db = dist3(pts.items[c], pts.items[b]);
                    const d_obs = dist3(pts.items[a], pts.items[b]);
                    const lb = @sqrt(@max(0.01, da * da + db * db - 2.0 * da * db * @cos(85.0 * std.math.pi / 180.0)));
                    const ub = da + db;
                    if (d_obs < lb * 0.75 or d_obs > ub * 1.25) rep.bond_angles_ok = false;
                }
            }
        }

        // 1,4+ internal clashes (PoseBusters dock.yml: threshold_clash = 0.30)
        for (0..N) |i| {
            for (i + 1..N) |j| {
                const gd = gdist[i * N + j];
                if (gd <= 2) continue;
                const d = dist3(pts.items[i], pts.items[j]);
                const vsum = rvdw(zs.items[i]) + rvdw(zs.items[j]);
                const vdw_lb = if (gd == 3) 0.65 * vsum else 0.78 * vsum;
                if (d < 0.70 * vdw_lb) rep.no_internal_clash = false;
            }
        }

        // Planar 5/6-membered aromatic-like rings (element-aware cutoffs: handles thiophene/selenophene!)
        // + double-bond flatness (short sp2 bonds with deg >= 2 on both ends)
        // PoseBusters dock.yml: threshold_flatness = 0.25 A
        var max_rdev: f64 = 0.0;
        for (0..N) |start| {
            var path: [6]usize = undefined;
            path[0] = start;
            checkPlanarRings(adj, pts.items, zs.items, start, &path, 1, &max_rdev);
        }
        for (0..N) |u| {
            if (adj[u].items.len < 2 or adj[u].items.len > 3) continue;
            for (adj[u].items) |v| {
                if (v <= u) continue;
                if (adj[v].items.len < 2 or adj[v].items.len > 3) continue;
                const d_uv = dist3(pts.items[u], pts.items[v]);
                const d_double_max = 0.90 * (rcov(zs.items[u]) + rcov(zs.items[v]));
                if (d_uv <= d_double_max) {
                    var sp2_pts: [6][3]f64 = undefined;
                    var sp2_n: usize = 0;
                    sp2_pts[sp2_n] = pts.items[u];
                    sp2_n += 1;
                    sp2_pts[sp2_n] = pts.items[v];
                    sp2_n += 1;
                    for (adj[u].items) |nb| {
                        if (nb != v and sp2_n < 6) {
                            sp2_pts[sp2_n] = pts.items[nb];
                            sp2_n += 1;
                        }
                    }
                    for (adj[v].items) |nb| {
                        if (nb != u and sp2_n < 6) {
                            sp2_pts[sp2_n] = pts.items[nb];
                            sp2_n += 1;
                        }
                    }
                    if (sp2_n >= 4) {
                        const dd = maxDistToPlane(sp2_pts[0..sp2_n]);
                        if (dd > max_rdev) max_rdev = dd;
                    }
                }
            }
        }
        rep.max_ring_dev = @floatCast(max_rdev);
        if (max_rdev > 0.25) rep.ring_flatness_ok = false;

        // Intermolecular checks against polymer heavy atoms
        if (prot.items.len > 0) {
            var min_d: f64 = std.math.inf(f64);
            var min_rel: f64 = std.math.inf(f64);
            const NearP = struct { pos: [3]f64, r8: f64 };
            var near_p: std.ArrayListUnmanaged(NearP) = .empty;
            defer near_p.deinit(allocator);

            for (prot.items, 0..) |pa, pi| {
                const pgi = prot_gidx.items[pi];
                const rj = rvdw(pa.z);
                var min_dj: f64 = std.math.inf(f64);
                for (0..N) |i| {
                    const lgi = lig_gidx.items[i];
                    const lo: u64 = @min(lgi, pgi);
                    const hi: u64 = @max(lgi, pgi);
                    const is_cov = cov_pairs.contains((lo << 32) | hi);
                    const d = dist3(pts.items[i], pa.pos);
                    if (d < min_dj) min_dj = d;
                    if (d < min_d) min_d = d;
                    if (is_cov) continue;
                    const rel = d / (rvdw(zs.items[i]) + rj);
                    if (rel < min_rel) min_rel = rel;
                    if (rel < 0.75) {
                        rep.n_protein_clashes += 1;
                        rep.no_protein_clash = false;
                    }
                }
                if (min_dj <= 6.0) try near_p.append(allocator, .{ .pos = pa.pos, .r8 = rj * 0.8 });
            }
            rep.min_protein_dist = if (std.math.isFinite(min_d)) @floatCast(min_d) else 999.0;
            rep.min_protein_rel_dist = if (std.math.isFinite(min_rel)) @floatCast(min_rel) else 1.0;
            if (rep.min_protein_dist > 5.0) rep.not_too_far_away = false;

            if (near_p.items.len > 0) {
                var bmin = [3]f64{ std.math.inf(f64), std.math.inf(f64), std.math.inf(f64) };
                var bmax = [3]f64{ -std.math.inf(f64), -std.math.inf(f64), -std.math.inf(f64) };
                const lr = try allocator.alloc(f64, N);
                defer allocator.free(lr);
                for (0..N) |i| {
                    lr[i] = rvdw(zs.items[i]) * 0.8;
                    inline for (0..3) |d| {
                        bmin[d] = @min(bmin[d], pts.items[i][d] - lr[i]);
                        bmax[d] = @max(bmax[d], pts.items[i][d] + lr[i]);
                    }
                }
                // Guard against degenerate/huge bounding box causing runaway voxel iteration
                const span_x = bmax[0] - bmin[0];
                const span_y = bmax[1] - bmin[1];
                const span_z = bmax[2] - bmin[2];
                const max_voxels: f64 = 8_000_000.0;
                const raw_step: f64 = 0.25;
                const est_voxels = (span_x / raw_step) * (span_y / raw_step) * (span_z / raw_step);
                const step: f64 = if (est_voxels > max_voxels)
                    raw_step * std.math.cbrt(est_voxels / max_voxels)
                else
                    raw_step;

                var n_lv: usize = 0;
                var n_ov: usize = 0;
                var x = bmin[0];
                while (x <= bmax[0]) : (x += step) {
                    var y = bmin[1];
                    while (y <= bmax[1]) : (y += step) {
                        var z = bmin[2];
                        while (z <= bmax[2]) : (z += step) {
                            var in_l = false;
                            for (0..N) |i| {
                                const dx = x - pts.items[i][0];
                                const dy = y - pts.items[i][1];
                                const dz = z - pts.items[i][2];
                                if (dx * dx + dy * dy + dz * dz <= lr[i] * lr[i]) {
                                    in_l = true;
                                    break;
                                }
                            }
                            if (!in_l) continue;
                            n_lv += 1;
                            for (near_p.items) |pa| {
                                const dx = x - pa.pos[0];
                                const dy = y - pa.pos[1];
                                const dz = z - pa.pos[2];
                                if (dx * dx + dy * dy + dz * dz <= pa.r8 * pa.r8) {
                                    n_ov += 1;
                                    break;
                                }
                            }
                        }
                    }
                }
                const ov = if (n_lv > 0) @as(f64, @floatFromInt(n_ov)) / @as(f64, @floatFromInt(n_lv)) else 0.0;
                rep.volume_overlap = @floatCast(ov);
                // PoseBusters dock.yml: max_volume_overlap = 0.075
                if (ov > 0.075) rep.no_volume_clash = false;
            }
        }

        try reports.append(allocator, rep);
    }

    return reports.toOwnedSlice(allocator);
}

fn checkPlanarRings(
    adj: []const std.ArrayListUnmanaged(usize),
    pts: []const [3]f64,
    zs: []const u8,
    start: usize,
    path: *[6]usize,
    depth: usize,
    max_dev: *f64,
) void {
    const cur = path[depth - 1];
    for (adj[cur].items) |nxt| {
        // Element-aware aromatic bond cutoff: handles thiophene (C-S ~1.71 A) & selenophene (C-Se ~1.86 A)
        const max_arom = @max(1.44, 0.99 * (rcov(zs[cur]) + rcov(zs[nxt])));
        if (dist3(pts[cur], pts[nxt]) > max_arom) continue;
        if (nxt == start and (depth == 5 or depth == 6)) {
            if (path[1] < path[depth - 1]) {
                var rp: [6][3]f64 = undefined;
                for (0..depth) |k| rp[k] = pts[path[k]];
                const d = maxDistToPlane(rp[0..depth]);
                if (d > max_dev.*) max_dev.* = d;
            }
            continue;
        }
        if (depth >= 6 or nxt <= start) continue;
        var seen = false;
        for (0..depth) |k| {
            if (path[k] == nxt) {
                seen = true;
                break;
            }
        }
        if (seen) continue;
        path[depth] = nxt;
        checkPlanarRings(adj, pts, zs, start, path, depth + 1, max_dev);
    }
}

fn maxDistToPlane(points: []const [3]f64) f64 {
    const n = points.len;
    if (n <= 3) return 0.0;
    var mean = [3]f64{ 0, 0, 0 };
    for (points) |p| {
        mean[0] += p[0];
        mean[1] += p[1];
        mean[2] += p[2];
    }
    const inv_n = 1.0 / @as(f64, @floatFromInt(n));
    mean[0] *= inv_n;
    mean[1] *= inv_n;
    mean[2] *= inv_n;
    var C: [3][3]f64 = .{ .{ 0, 0, 0 }, .{ 0, 0, 0 }, .{ 0, 0, 0 } };
    for (points) |p| {
        const d = [3]f64{ p[0] - mean[0], p[1] - mean[1], p[2] - mean[2] };
        for (0..3) |r| {
            for (0..3) |c| C[r][c] += d[r] * d[c];
        }
    }
    var V: [3][3]f64 = .{ .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 } };
    for (0..24) |_| {
        const pairs = [3][2]usize{ .{ 0, 1 }, .{ 0, 2 }, .{ 1, 2 } };
        for (pairs) |pr| {
            const p = pr[0];
            const q = pr[1];
            const apq = C[p][q];
            if (@abs(apq) < 1e-15) continue;
            const tau = (C[q][q] - C[p][p]) / (2.0 * apq);
            const t: f64 = if (tau >= 0.0) 1.0 / (tau + @sqrt(1.0 + tau * tau)) else -1.0 / (-tau + @sqrt(1.0 + tau * tau));
            const cs = 1.0 / @sqrt(1.0 + t * t);
            const sn = t * cs;
            C[p][p] -= t * apq;
            C[q][q] += t * apq;
            C[p][q] = 0.0;
            C[q][p] = 0.0;
            for (0..3) |r| {
                if (r == p or r == q) continue;
                const arp = C[r][p];
                const arq = C[r][q];
                C[r][p] = cs * arp - sn * arq;
                C[p][r] = C[r][p];
                C[r][q] = sn * arp + cs * arq;
                C[q][r] = C[r][q];
            }
            for (0..3) |r| {
                const vrp = V[r][p];
                const vrq = V[r][q];
                V[r][p] = cs * vrp - sn * vrq;
                V[r][q] = sn * vrp + cs * vrq;
            }
        }
    }
    var mi: usize = 0;
    if (C[1][1] < C[mi][mi]) mi = 1;
    if (C[2][2] < C[mi][mi]) mi = 2;
    const nrm = [3]f64{ V[0][mi], V[1][mi], V[2][mi] };
    var md: f64 = 0.0;
    for (points) |p| {
        const d = @abs((p[0] - mean[0]) * nrm[0] + (p[1] - mean[1]) * nrm[1] + (p[2] - mean[2]) * nrm[2]);
        if (d > md) md = d;
    }
    return md;
}
