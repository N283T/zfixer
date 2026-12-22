//! Ported from propka/determinant.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! A determinant is a contribution of one group to the pKa of another.

const Group = @import("group.zig").Group;

pub const Determinant = struct {
    group: *Group,
    label: []const u8,
    value: f64,

    pub fn init(group: *Group, value: f64) Determinant {
        return .{ .group = group, .label = group.label, .value = value };
    }
};
