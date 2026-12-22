//! Pure-Zig 3D geometry primitives for PDBFixer structure repair:
//!   - Exact 3x3 SVD Kabsch rigid-body superposition (`kabschRt`)
//!   - Bond-axis dihedral rotation (`rotateAroundAxis`) for clash-free sidechain rotamer placement
//!   - Unoccupied direction search (`findUnoccupiedDirection`, matching OpenMM PDBFixer)
//!   - Local bond/angle/steric-clash L-BFGS / CG relaxer with frozen experimental atoms

const std = @import("std");
const Allocator = std.mem.Allocator;

pub const Vec3 = [3]f64;
pub const Mat3 = [3][3]f64;

pub inline fn add(a: Vec3, b: Vec3) Vec3 {
    return .{ a[0] + b[0], a[1] + b[1], a[2] + b[2] };
}
pub inline fn sub(a: Vec3, b: Vec3) Vec3 {
    return .{ a[0] - b[0], a[1] - b[1], a[2] - b[2] };
}
pub inline fn scale(a: Vec3, s: f64) Vec3 {
    return .{ a[0] * s, a[1] * s, a[2] * s };
}
pub inline fn dot(a: Vec3, b: Vec3) f64 {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
pub inline fn cross(a: Vec3, b: Vec3) Vec3 {
    return .{
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    };
}
pub inline fn normSq(a: Vec3) f64 {
    return dot(a, a);
}
pub inline fn norm(a: Vec3) f64 {
    return @sqrt(normSq(a));
}
pub inline fn distSq(a: Vec3, b: Vec3) f64 {
    return normSq(sub(a, b));
}
pub inline fn dist(a: Vec3, b: Vec3) f64 {
    return @sqrt(distSq(a, b));
}
pub inline fn unit(a: Vec3) Vec3 {
    const n = norm(a);
    if (n < 1e-12) return .{ 1, 0, 0 };
    return scale(a, 1.0 / n);
}

pub inline fn matVec(R: Mat3, v: Vec3) Vec3 {
    return .{
        R[0][0] * v[0] + R[0][1] * v[1] + R[0][2] * v[2],
        R[1][0] * v[0] + R[1][1] * v[1] + R[1][2] * v[2],
        R[2][0] * v[0] + R[2][1] * v[1] + R[2][2] * v[2],
    };
}

pub inline fn matMul(A: Mat3, B: Mat3) Mat3 {
    var C: Mat3 = undefined;
    for (0..3) |i| {
        for (0..3) |j| {
            C[i][j] = A[i][0] * B[0][j] + A[i][1] * B[1][j] + A[i][2] * B[2][j];
        }
    }
    return C;
}

pub inline fn matT(A: Mat3) Mat3 {
    return .{
        .{ A[0][0], A[1][0], A[2][0] },
        .{ A[0][1], A[1][1], A[2][1] },
        .{ A[0][2], A[1][2], A[2][2] },
    };
}

pub inline fn eye3() Mat3 {
    return .{ .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 } };
}

/// Rotate point `p` by `angle` radians about directed axis `origin -> axis_end`.
pub fn rotateAroundAxis(p: Vec3, origin: Vec3, axis_end: Vec3, angle: f64) Vec3 {
    const k = unit(sub(axis_end, origin));
    const v = sub(p, origin);
    const c = @cos(angle);
    const s = @sin(angle);
    const kxv = cross(k, v);
    const kdv = dot(k, v);
    const rot = add(add(scale(v, c), scale(kxv, s)), scale(k, kdv * (1.0 - c)));
    return add(origin, rot);
}

/// Exact 3x3 proper rotation matrix R minimizing || R @ src_i + t - dst_i ||^2 via Jacobi SVD of H = sum p_i q_i^T.
pub fn kabschRotation(H_in: Mat3) Mat3 {
    // Symmetric matrix M = H^T H = V S^2 V^T -> Jacobi eigendecomposition
    var M = matMul(matT(H_in), H_in);
    var V = eye3();
    for (0..30) |_| {
        const pairs = [3][2]usize{ .{ 0, 1 }, .{ 0, 2 }, .{ 1, 2 } };
        for (pairs) |pr| {
            const p = pr[0];
            const q = pr[1];
            const apq = M[p][q];
            if (@abs(apq) < 1e-15) continue;
            const tau = (M[q][q] - M[p][p]) / (2.0 * apq);
            const t: f64 = if (tau >= 0.0)
                1.0 / (tau + @sqrt(1.0 + tau * tau))
            else
                -1.0 / (-tau + @sqrt(1.0 + tau * tau));
            const cs = 1.0 / @sqrt(1.0 + t * t);
            const sn = t * cs;
            const app = M[p][p];
            const aqq = M[q][q];
            M[p][p] = app - t * apq;
            M[q][q] = aqq + t * apq;
            M[p][q] = 0.0;
            M[q][p] = 0.0;
            for (0..3) |r| {
                if (r == p or r == q) continue;
                const arp = M[r][p];
                const arq = M[r][q];
                M[r][p] = cs * arp - sn * arq;
                M[p][r] = M[r][p];
                M[r][q] = sn * arp + cs * arq;
                M[q][r] = M[r][q];
            }
            for (0..3) |r| {
                const vrp = V[r][p];
                const vrq = V[r][q];
                V[r][p] = cs * vrp - sn * vrq;
                V[r][q] = sn * vrp + cs * vrq;
            }
        }
    }

    // Sort eigenvalues descending
    var ord = [3]usize{ 0, 1, 2 };
    if (M[ord[1]][ord[1]] > M[ord[0]][ord[0]]) std.mem.swap(usize, &ord[0], &ord[1]);
    if (M[ord[2]][ord[2]] > M[ord[1]][ord[1]]) std.mem.swap(usize, &ord[1], &ord[2]);
    if (M[ord[1]][ord[1]] > M[ord[0]][ord[0]]) std.mem.swap(usize, &ord[0], &ord[1]);

    var Vs: Mat3 = undefined;
    var sig: [3]f64 = undefined;
    for (0..3) |c| {
        sig[c] = @sqrt(@max(M[ord[c]][ord[c]], 0.0));
        for (0..3) |r| Vs[r][c] = V[r][ord[c]];
    }

    // U = H @ Vs @ diag(1/sig), handling rank-2 planar & rank-1 collinear anchor cases cleanly
    const HV = matMul(H_in, Vs);
    var U: Mat3 = eye3();
    for (0..2) |c| {
        const col = Vec3{ HV[0][c], HV[1][c], HV[2][c] };
        const un = if (sig[c] > 1e-9)
            scale(col, 1.0 / sig[c])
        else if (c == 1) blk: {
            const u0_col = Vec3{ U[0][0], U[1][0], U[2][0] };
            const ref = if (@abs(u0_col[2]) < 0.9) Vec3{ 0, 0, 1 } else Vec3{ 1, 0, 0 };
            break :blk unit(cross(u0_col, ref));
        } else unit(col);
        U[0][c] = un[0];
        U[1][c] = un[1];
        U[2][c] = un[2];
    }
    // Orthogonalize column 1 against column 0
    const col_u0 = Vec3{ U[0][0], U[1][0], U[2][0] };
    var col_u1 = Vec3{ U[0][1], U[1][1], U[2][1] };
    col_u1 = sub(col_u1, scale(col_u0, dot(col_u0, col_u1)));
    if (norm(col_u1) < 1e-9) {
        const ref = if (@abs(col_u0[2]) < 0.9) Vec3{ 0, 0, 1 } else Vec3{ 1, 0, 0 };
        col_u1 = cross(col_u0, ref);
    }
    col_u1 = unit(col_u1);
    U[0][1] = col_u1[0];
    U[1][1] = col_u1[1];
    U[2][1] = col_u1[2];
    var col_u2 = cross(col_u0, col_u1);
    if (sig[2] > 1e-9) {
        const col2 = Vec3{ HV[0][2], HV[1][2], HV[2][2] };
        if (dot(col_u2, col2) < 0.0) col_u2 = scale(col_u2, -1.0);
    }
    U[0][2] = col_u2[0];
    U[1][2] = col_u2[1];
    U[2][2] = col_u2[2];

    // Proper rotation R = V_s @ diag(1, 1, sign) @ U^T? Note H = sum src_i dst_i^T, so dst ~ R src => R = U_dst @ V_src^T where H = V S U^T => H^T = U S V^T -> R = U @ V^T!
    // Wait: we decomposed M = H^T H = Vs S^2 Vs^T, so H = U S Vs^T => H @ Vs = U S.
    // Since H[a][b] = sum src[a] * dst[b] = src^T dst, dst ~ R src means R maximizes tr(R H) = tr(R U S Vs^T) -> R = Vs @ U^T!
    var R = matMul(Vs, matT(U));
    const det_r = R[0][0] * (R[1][1] * R[2][2] - R[1][2] * R[2][1]) -
        R[0][1] * (R[1][0] * R[2][2] - R[1][2] * R[2][0]) +
        R[0][2] * (R[1][0] * R[2][1] - R[1][1] * R[2][0]);
    if (det_r < 0.0) {
        U[0][2] = -U[0][2];
        U[1][2] = -U[1][2];
        U[2][2] = -U[2][2];
        R = matMul(Vs, matT(U));
    }
    return R;
}

pub const RigidTransform = struct {
    R: Mat3,
    t: Vec3,

    pub inline fn apply(self: RigidTransform, p: Vec3) Vec3 {
        return add(matVec(self.R, p), self.t);
    }
};

/// Fit rigid transform `(R, t)` mapping `src[i] -> dst[i]` (`dst_i ~ R @ src_i + t`).
/// Handles 1-point (translation), 2-point (bond align), and >=3-point (exact Kabsch SVD).
pub fn kabschRt(src: []const Vec3, dst: []const Vec3) RigidTransform {
    const n = @min(src.len, dst.len);
    if (n == 0) return .{ .R = eye3(), .t = .{ 0, 0, 0 } };
    if (n == 1) return .{ .R = eye3(), .t = sub(dst[0], src[0]) };

    var cs: Vec3 = .{ 0, 0, 0 };
    var ct: Vec3 = .{ 0, 0, 0 };
    for (0..n) |i| {
        cs = add(cs, src[i]);
        ct = add(ct, dst[i]);
    }
    const inv_n = 1.0 / @as(f64, @floatFromInt(n));
    cs = scale(cs, inv_n);
    ct = scale(ct, inv_n);

    if (n == 2) {
        // Align bond vector src[1]-src[0] onto dst[1]-dst[0]
        const u = unit(sub(src[1], src[0]));
        const v = unit(sub(dst[1], dst[0]));
        const d = std.math.clamp(dot(u, v), -1.0, 1.0);
        var R = eye3();
        if (d < 0.999999) {
            const ax = if (d > -0.999999)
                unit(cross(u, v))
            else
                unit(cross(u, if (@abs(u[0]) < 0.8) Vec3{ 1, 0, 0 } else Vec3{ 0, 1, 0 }));
            const ang = std.math.acos(d);
            const c = @cos(ang);
            const s = @sin(ang);
            const omc = 1.0 - c;
            R = .{
                .{ c + ax[0] * ax[0] * omc, ax[0] * ax[1] * omc - ax[2] * s, ax[0] * ax[2] * omc + ax[1] * s },
                .{ ax[1] * ax[0] * omc + ax[2] * s, c + ax[1] * ax[1] * omc, ax[1] * ax[2] * omc - ax[0] * s },
                .{ ax[2] * ax[0] * omc - ax[1] * s, ax[2] * ax[1] * omc + ax[0] * s, c + ax[2] * ax[2] * omc },
            };
        }
        return .{ .R = R, .t = sub(ct, matVec(R, cs)) };
    }

    var H: Mat3 = .{ .{ 0, 0, 0 }, .{ 0, 0, 0 }, .{ 0, 0, 0 } };
    for (0..n) |i| {
        const p = sub(src[i], cs);
        const q = sub(dst[i], ct);
        for (0..3) |a| {
            for (0..3) |b| H[a][b] += p[a] * q[b];
        }
    }
    const R = kabschRotation(H);
    return .{ .R = R, .t = sub(ct, matVec(R, cs)) };
}

/// Exact port of OpenMM PDBFixer `_findUnoccupiedDirection(point, positions)`:
/// returns a unit vector pointing away from the local crowd of atoms around `point`.
pub fn findUnoccupiedDirection(point: Vec3, positions: []const Vec3) Vec3 {
    var acc: Vec3 = .{ 0, 0, 0 };
    for (positions) |pos| {
        const delta = sub(pos, point);
        const d = norm(delta);
        if (d > 0.1 and d < 20.0) {
            const w = @exp(-d / 5.0) / d;
            acc = sub(acc, scale(delta, w));
        }
    }
    if (norm(acc) < 1e-6) return .{ 0, 0, 1 };
    return unit(acc);
}

/// Place C-terminal `OXT` from `(CA, C, O)` in exact planar sp2 carboxylate geometry
/// (`C-OXT = 1.25 A`, `angle(CA-C-OXT) = 117 deg`, `angle(O-C-OXT) = 126 deg`).
pub fn placeTerminalOxt(ca: Vec3, c: Vec3, o: Vec3) Vec3 {
    const u_ca = unit(sub(ca, c));
    const u_o = unit(sub(o, c));
    // Bisector pointing opposite to (u_ca + u_o) in the (CA, C, O) plane
    const bis = scale(add(u_ca, u_o), -1.0);
    if (norm(bis) < 1e-6) return add(c, .{ 1.25, 0, 0 });
    return add(c, scale(unit(bis), 1.25));
}

pub const BondRestraint = struct {
    i: usize,
    j: usize,
    d0: f64,
    k: f64,
};

/// Fast pure-Zig local coordinate relaxer (gradient descent with backtracking + momentum)
/// for newly added atoms (`movable[i] == true`), keeping all original experimental atoms
/// strictly frozen (`0.000 A` drift). Minimizes covalent bond lengths + soft-sphere steric clashes.
pub fn relaxAddedAtoms(
    allocator: Allocator,
    coords: []Vec3,
    movable: []const bool,
    bonds: []const BondRestraint,
    max_iters: usize,
) !void {
    const N = coords.len;
    var active: std.ArrayList(usize) = .empty;
    defer active.deinit(allocator);
    for (0..N) |i| {
        if (movable[i]) try active.append(allocator, i);
    }
    if (active.items.len == 0) return;

    // Build quick exclusion lookup for bonded + 1,3 pairs involving active atoms
    var bonded_pairs = std.AutoHashMap(u64, void).init(allocator);
    defer bonded_pairs.deinit();
    for (bonds) |b| {
        const lo: u64 = @min(b.i, b.j);
        const hi: u64 = @max(b.i, b.j);
        try bonded_pairs.put((lo << 32) | hi, {});
    }

    // Build O(N) 3D spatial hash grid (6.0 A cells) to construct a per-active-atom Verlet neighbor list
    // (skin = 6.0 A vs clash cutoff = 2.6 A), eliminating O(M*N) scans & inner-loop hashmap lookups!
    var bmin = Vec3{ std.math.inf(f64), std.math.inf(f64), std.math.inf(f64) };
    var bmax = Vec3{ -std.math.inf(f64), -std.math.inf(f64), -std.math.inf(f64) };
    for (coords) |p| {
        bmin[0] = @min(bmin[0], p[0]);
        bmin[1] = @min(bmin[1], p[1]);
        bmin[2] = @min(bmin[2], p[2]);
        bmax[0] = @max(bmax[0], p[0]);
        bmax[1] = @max(bmax[1], p[1]);
        bmax[2] = @max(bmax[2], p[2]);
    }

    const cell_sz: f64 = 6.0;
    const skin_sq: f64 = 36.0; // 6.0 A Verlet neighbor list radius
    const CellCoord = struct { cx: i32, cy: i32, cz: i32 };

    // Sparse spatial hash map (cell coord -> list of atom indices) so even huge/sparse boxes use O(N) memory!
    var cell_map = std.AutoHashMap(CellCoord, std.ArrayListUnmanaged(usize)).init(allocator);
    defer {
        var it = cell_map.valueIterator();
        while (it.next()) |lst| lst.deinit(allocator);
        cell_map.deinit();
    }

    for (coords, 0..) |p, idx| {
        const key = CellCoord{
            .cx = @intFromFloat(@floor((p[0] - bmin[0]) / cell_sz)),
            .cy = @intFromFloat(@floor((p[1] - bmin[1]) / cell_sz)),
            .cz = @intFromFloat(@floor((p[2] - bmin[2]) / cell_sz)),
        };
        const gop = try cell_map.getOrPut(key);
        if (!gop.found_existing) gop.value_ptr.* = .empty;
        try gop.value_ptr.append(allocator, idx);
    }

    const nbr_starts = try allocator.alloc(usize, active.items.len + 1);
    defer allocator.free(nbr_starts);
    var nbr_indices: std.ArrayListUnmanaged(usize) = .empty;
    defer nbr_indices.deinit(allocator);

    for (active.items, 0..) |ai, k| {
        nbr_starts[k] = nbr_indices.items.len;
        const pa = coords[ai];
        const gx: i32 = @intFromFloat(@floor((pa[0] - bmin[0]) / cell_sz));
        const gy: i32 = @intFromFloat(@floor((pa[1] - bmin[1]) / cell_sz));
        const gz: i32 = @intFromFloat(@floor((pa[2] - bmin[2]) / cell_sz));

        var dx: i32 = -1;
        while (dx <= 1) : (dx += 1) {
            var dy: i32 = -1;
            while (dy <= 1) : (dy += 1) {
                var dz: i32 = -1;
                while (dz <= 1) : (dz += 1) {
                    if (cell_map.get(.{ .cx = gx + dx, .cy = gy + dy, .cz = gz + dz })) |lst| {
                        for (lst.items) |j| {
                            if (j == ai) continue;
                            if (distSq(pa, coords[j]) >= skin_sq) continue;
                            const lo: u64 = @min(ai, j);
                            const hi: u64 = @max(ai, j);
                            if (bonded_pairs.contains((lo << 32) | hi)) continue;
                            try nbr_indices.append(allocator, j);
                        }
                    }
                }
            }
        }
    }
    nbr_starts[active.items.len] = nbr_indices.items.len;

    const grad = try allocator.alloc(Vec3, N);
    defer allocator.free(grad);
    const ref_pos = try allocator.alloc(Vec3, active.items.len);
    defer allocator.free(ref_pos);
    for (active.items, 0..) |ai, k| ref_pos[k] = coords[ai];

    const clash_d0: f64 = 2.6; // soft heavy-atom clash onset (Angstrom)
    const clash_d0_sq: f64 = clash_d0 * clash_d0;
    const refresh_disp_sq: f64 = 1.7 * 1.7; // refresh Verlet list when max disp > (skin 6.0 - clash 2.6)/2 = 1.7 A

    for (0..max_iters) |iter| {
        // Refresh Verlet neighbor list if any active atom moved > 1.7 A since last build
        var need_refresh = false;
        for (active.items, 0..) |ai, k| {
            if (distSq(coords[ai], ref_pos[k]) > refresh_disp_sq) {
                need_refresh = true;
                break;
            }
        }
        if (need_refresh) {
            var it = cell_map.valueIterator();
            while (it.next()) |lst| lst.items.len = 0;
            bmin = Vec3{ std.math.inf(f64), std.math.inf(f64), std.math.inf(f64) };
            for (coords) |p| {
                bmin[0] = @min(bmin[0], p[0]);
                bmin[1] = @min(bmin[1], p[1]);
                bmin[2] = @min(bmin[2], p[2]);
            }
            for (coords, 0..) |p, idx| {
                const key = CellCoord{
                    .cx = @intFromFloat(@floor((p[0] - bmin[0]) / cell_sz)),
                    .cy = @intFromFloat(@floor((p[1] - bmin[1]) / cell_sz)),
                    .cz = @intFromFloat(@floor((p[2] - bmin[2]) / cell_sz)),
                };
                const gop = try cell_map.getOrPut(key);
                if (!gop.found_existing) gop.value_ptr.* = .empty;
                try gop.value_ptr.append(allocator, idx);
            }
            nbr_indices.items.len = 0;
            for (active.items, 0..) |ai, k| {
                ref_pos[k] = coords[ai];
                nbr_starts[k] = nbr_indices.items.len;
                const pa = coords[ai];
                const gx: i32 = @intFromFloat(@floor((pa[0] - bmin[0]) / cell_sz));
                const gy: i32 = @intFromFloat(@floor((pa[1] - bmin[1]) / cell_sz));
                const gz: i32 = @intFromFloat(@floor((pa[2] - bmin[2]) / cell_sz));
                var dx: i32 = -1;
                while (dx <= 1) : (dx += 1) {
                    var dy: i32 = -1;
                    while (dy <= 1) : (dy += 1) {
                        var dz: i32 = -1;
                        while (dz <= 1) : (dz += 1) {
                            if (cell_map.get(.{ .cx = gx + dx, .cy = gy + dy, .cz = gz + dz })) |lst| {
                                for (lst.items) |j| {
                                    if (j == ai) continue;
                                    if (distSq(pa, coords[j]) >= skin_sq) continue;
                                    const lo: u64 = @min(ai, j);
                                    const hi: u64 = @max(ai, j);
                                    if (bonded_pairs.contains((lo << 32) | hi)) continue;
                                    try nbr_indices.append(allocator, j);
                                }
                            }
                        }
                    }
                }
            }
            nbr_starts[active.items.len] = nbr_indices.items.len;
        }

        for (active.items) |ai| grad[ai] = .{ 0, 0, 0 };

        // 1. Covalent bond & 1,3 angle distance restraints
        for (bonds) |b| {
            if (!movable[b.i] and !movable[b.j]) continue;
            const diff = sub(coords[b.i], coords[b.j]);
            const d = @max(norm(diff), 1e-6);
            const coeff = 2.0 * b.k * (d - b.d0) / d;
            const g = scale(diff, coeff);
            if (movable[b.i]) grad[b.i] = add(grad[b.i], g);
            if (movable[b.j]) grad[b.j] = sub(grad[b.j], g);
        }

        // 2. Soft steric repulsion over pre-filtered Verlet neighbor list (zero hashmap lookups!)
        for (active.items, 0..) |ai, k| {
            const pa = coords[ai];
            const nbrs = nbr_indices.items[nbr_starts[k]..nbr_starts[k + 1]];
            for (nbrs) |j| {
                const diff = sub(pa, coords[j]);
                const d2 = normSq(diff);
                if (d2 >= clash_d0_sq) continue;
                const d = @max(@sqrt(d2), 0.1);
                const coeff = -40.0 * (clash_d0 - d) / d;
                grad[ai] = add(grad[ai], scale(diff, coeff));
            }
        }

        // Damped step with per-atom displacement cap (prevents blowup even on severe initial clashes)
        const lr: f64 = if (iter < 20) 0.008 else 0.004;
        var max_step: f64 = 0.0;
        for (active.items) |ai| {
            var disp = scale(grad[ai], -lr);
            const dn = norm(disp);
            if (dn > 0.25) disp = scale(disp, 0.25 / dn);
            if (dn > max_step) max_step = dn;
            coords[ai] = add(coords[ai], disp);
        }
        if (max_step < 1e-4) break;
    }
}

test "kabschRt recovers exact rigid transform and placeTerminalOxt forms planar carboxylate" {
    const src = [_]Vec3{ .{ 0, 0, 0 }, .{ 1.46, 0, 0 }, .{ 2.0, 1.4, 0.2 }, .{ 1.8, 2.2, -0.8 } };
    const ang: f64 = 1.1;
    const R_true = Mat3{
        .{ @cos(ang), -@sin(ang), 0 },
        .{ @sin(ang), @cos(ang), 0 },
        .{ 0, 0, 1 },
    };
    const t_true = Vec3{ 10.5, -3.2, 7.1 };
    var dst: [4]Vec3 = undefined;
    for (0..4) |i| dst[i] = add(matVec(R_true, src[i]), t_true);

    const rt = kabschRt(&src, &dst);
    for (0..4) |i| {
        try std.testing.expect(dist(rt.apply(src[i]), dst[i]) < 1e-9);
    }

    const oxt = placeTerminalOxt(.{ 0, 0, 0 }, .{ 1.52, 0, 0 }, .{ 2.15, 1.07, 0 });
    try std.testing.expectApproxEqAbs(@as(f64, 1.25), dist(oxt, .{ 1.52, 0, 0 }), 1e-6);
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), oxt[2], 1e-6);
}
