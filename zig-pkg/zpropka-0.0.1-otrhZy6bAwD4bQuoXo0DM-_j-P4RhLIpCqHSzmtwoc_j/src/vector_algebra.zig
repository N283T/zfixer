//! Ported from propka/vector_algebra.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! Vector algebra for PROPKA. Operation order is kept identical to the
//! Python implementation so that results agree bit-for-bit.

const std = @import("std");
const pm = @import("pymath.zig");

pub const Vector = struct {
    x: f64 = 0.0,
    y: f64 = 0.0,
    z: f64 = 0.0,

    pub fn init(x: f64, y: f64, z: f64) Vector {
        return .{ .x = x, .y = y, .z = z };
    }

    /// `Vector(atom1=a)`: vector pointing to `a`.
    pub fn fromPoint(a: anytype) Vector {
        return .{ .x = a.x, .y = a.y, .z = a.z };
    }

    /// `Vector(atom1=a, atom2=b)`: inter-atomic vector a -> b.
    pub fn between(a: anytype, b: anytype) Vector {
        return .{ .x = b.x - a.x, .y = b.y - a.y, .z = b.z - a.z };
    }

    pub fn add(self: Vector, o: Vector) Vector {
        return .{ .x = self.x + o.x, .y = self.y + o.y, .z = self.z + o.z };
    }

    pub fn sub(self: Vector, o: Vector) Vector {
        return .{ .x = self.x - o.x, .y = self.y - o.y, .z = self.z - o.z };
    }

    pub fn dot(self: Vector, o: anytype) f64 {
        return self.x * o.x + self.y * o.y + self.z * o.z;
    }

    pub fn scale(self: Vector, s: f64) Vector {
        return .{ .x = self.x * s, .y = self.y * s, .z = self.z * s };
    }

    pub fn cross(self: Vector, o: Vector) Vector {
        return .{
            .x = self.y * o.z - self.z * o.y,
            .y = self.z * o.x - self.x * o.z,
            .z = self.x * o.y - self.y * o.x,
        };
    }

    pub fn neg(self: Vector) Vector {
        return .{ .x = -self.x, .y = -self.y, .z = -self.z };
    }

    pub fn sqLength(self: Vector) f64 {
        return self.x * self.x + self.y * self.y + self.z * self.z;
    }

    pub fn length(self: Vector) f64 {
        return pm.pySqrt(self.sqLength());
    }

    /// Returns a vector orthogonal to self.
    pub fn orthogonal(self: Vector) Vector {
        var res = Vector.init(self.y, -self.x, 0.0);
        if (@abs(self.y) < @abs(self.z)) {
            res = Vector.init(self.z, 0.0, -self.x);
        }
        return res;
    }

    /// Rescale vector to new length while preserving direction.
    pub fn rescale(self: Vector, new_length: f64) Vector {
        const frac = new_length / self.length();
        return .{ .x = self.x * frac, .y = self.y * frac, .z = self.z * frac };
    }
};

/// A 4-by-4 matrix (homogeneous coordinates; last row assumed (0,0,0,1)).
pub const Matrix4x4 = struct {
    a11: f64 = 0.0,
    a12: f64 = 0.0,
    a13: f64 = 0.0,
    a14: f64 = 0.0,
    a21: f64 = 0.0,
    a22: f64 = 0.0,
    a23: f64 = 0.0,
    a24: f64 = 0.0,
    a31: f64 = 0.0,
    a32: f64 = 0.0,
    a33: f64 = 0.0,
    a34: f64 = 0.0,

    pub fn mulVec(self: Matrix4x4, v: Vector) Vector {
        return .{
            .x = self.a11 * v.x + self.a12 * v.y + self.a13 * v.z + self.a14,
            .y = self.a21 * v.x + self.a22 * v.y + self.a23 * v.z + self.a24,
            .z = self.a31 * v.x + self.a32 * v.y + self.a33 * v.z + self.a34,
        };
    }
};

/// Angle between two vectors in radians.
pub fn angle(a: Vector, b: Vector) f64 {
    const d = a.dot(b);
    return pm.pyAcos(d / (a.length() * b.length()));
}

/// Rotate vector around an axis.
pub fn rotateVectorAroundAnAxis(theta: f64, axis_in: Vector, vec_in: Vector) Vector {
    var axis = axis_in;
    var vec = vec_in;
    var gamma: f64 = 0.0;
    if (axis.y != 0) {
        if (axis.x != 0) {
            gamma = -axis.x / @abs(axis.x) * pm.pyAsin(axis.y / (pm.pySqrt(axis.x * axis.x + axis.y * axis.y)));
        } else {
            gamma = std.math.pi / 2.0;
        }
        const rot_z = rotateAtomsAroundZAxis(gamma);
        vec = rot_z.mulVec(vec);
        axis = rot_z.mulVec(axis);
    }
    var beta: f64 = 0.0;
    if (axis.x != 0) {
        beta = -axis.x / @abs(axis.x) * pm.pyAcos(axis.z / pm.pySqrt(axis.x * axis.x + axis.z * axis.z));
        const rot_y = rotateAtomsAroundYAxis(beta);
        vec = rot_y.mulVec(vec);
        axis = rot_y.mulVec(axis);
    }
    const rot_z1 = rotateAtomsAroundZAxis(theta);
    vec = rot_z1.mulVec(vec);
    const rot_y1 = rotateAtomsAroundYAxis(-beta);
    vec = rot_y1.mulVec(vec);
    const rot_z2 = rotateAtomsAroundZAxis(-gamma);
    vec = rot_z2.mulVec(vec);
    return vec;
}

pub fn rotateAtomsAroundZAxis(theta: f64) Matrix4x4 {
    return .{
        .a11 = pm.pyCos(theta),
        .a12 = -pm.pySin(theta),
        .a13 = 0.0,
        .a14 = 0.0,
        .a21 = pm.pySin(theta),
        .a22 = pm.pyCos(theta),
        .a23 = 0.0,
        .a24 = 0.0,
        .a31 = 0.0,
        .a32 = 0.0,
        .a33 = 1.0,
        .a34 = 0.0,
    };
}

pub fn rotateAtomsAroundYAxis(theta: f64) Matrix4x4 {
    return .{
        .a11 = pm.pyCos(theta),
        .a12 = 0.0,
        .a13 = pm.pySin(theta),
        .a14 = 0.0,
        .a21 = 0.0,
        .a22 = 1.0,
        .a23 = 0.0,
        .a24 = 0.0,
        .a31 = -pm.pySin(theta),
        .a32 = 0.0,
        .a33 = pm.pyCos(theta),
        .a34 = 0.0,
    };
}

test "rotate 90 degrees around z" {
    const v = rotateVectorAroundAnAxis(std.math.pi / 2.0, Vector.init(0, 0, 1), Vector.init(1, 0, 0));
    try std.testing.expectApproxEqAbs(@as(f64, 0.0), v.x, 1e-12);
    try std.testing.expectApproxEqAbs(@as(f64, 1.0), v.y, 1e-12);
}
