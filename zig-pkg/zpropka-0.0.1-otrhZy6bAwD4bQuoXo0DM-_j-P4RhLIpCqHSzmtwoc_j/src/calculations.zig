//! Ported from propka/calculations.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! Mathematical helper functions.

const pm = @import("pymath.zig");

/// Maximum distance used to bound calculations of smallest distance.
pub const MAX_DISTANCE: f64 = 1e6;

/// Squared distance between two objects with x/y/z fields.
pub fn squaredDistance(a1: anytype, a2: anytype) f64 {
    const dx = a2.x - a1.x;
    const dy = a2.y - a1.y;
    const dz = a2.z - a1.z;
    return dx * dx + dy * dy + dz * dz;
}

pub fn distance(a1: anytype, a2: anytype) f64 {
    return pm.pySqrt(squaredDistance(a1, a2));
}

pub fn SmallestDistance(comptime T: type) type {
    return struct {
        atom1: ?T,
        dist: f64,
        atom2: ?T,
    };
}

/// Smallest distance between two groups of atoms (first strict minimum wins).
pub fn getSmallestDistance(comptime T: type, atoms1: []const T, atoms2: []const T) SmallestDistance(T) {
    var res_dist: f64 = MAX_DISTANCE;
    var res1: ?T = null;
    var res2: ?T = null;
    for (atoms1) |a1| {
        for (atoms2) |a2| {
            const d = squaredDistance(a1, a2);
            if (d < res_dist) {
                res_dist = d;
                res1 = a1;
                res2 = a2;
            }
        }
    }
    return .{ .atom1 = res1, .dist = pm.pySqrt(res_dist), .atom2 = res2 };
}
