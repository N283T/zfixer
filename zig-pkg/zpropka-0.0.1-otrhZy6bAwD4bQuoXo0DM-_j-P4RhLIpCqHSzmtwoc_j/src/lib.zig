//! Ported from propka/lib.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! Options and small helpers used to set up a PROPKA calculation.

const std = @import("std");
const pm = @import("pymath.zig");
const Allocator = std.mem.Allocator;

pub const ResidueId = struct {
    chain: []const u8,
    resnum: i64,
    inscode: []const u8,
};

/// Calculation options (subset of PROPKA's command-line options that
/// influence the calculation or output).
pub const Options = struct {
    chains: ?[]const []const u8 = null,
    display_coupled_residues: bool = false,
    grid: [3]f64 = .{ 0.0, 14.0, 0.1 },
    keep_protons: bool = false,
    protonate_all: bool = false,
    titrate_only: ?[]const ResidueId = null,
    window: [3]f64 = .{ 0.0, 14.0, 1.0 },
    reference: []const u8 = "neutral",
};

/// Parse a residue string "chain:resnum[inscode]".
pub fn parseResString(res_str: []const u8) !ResidueId {
    var it = std.mem.splitScalar(u8, res_str, ':');
    const chain = it.next() orelse return error.InvalidResidueString;
    const resnum_str = it.next() orelse return error.InvalidResidueString;
    if (it.next() != null) return error.InvalidResidueString;
    if (pm.parseInt(resnum_str)) |n| {
        return .{ .chain = chain, .resnum = n, .inscode = " " };
    } else |_| {
        if (resnum_str.len == 0) return error.InvalidResidueNumber;
        const n = pm.parseInt(resnum_str[0 .. resnum_str.len - 1]) catch return error.InvalidResidueNumber;
        return .{ .chain = chain, .resnum = n, .inscode = resnum_str[resnum_str.len - 1 ..] };
    }
}

/// Parse a comma-separated `--titrate_only` list.
pub fn parseResList(gpa: Allocator, s: []const u8) ![]ResidueId {
    var list: std.ArrayList(ResidueId) = .empty;
    var it = std.mem.splitScalar(u8, s, ',');
    while (it.next()) |r| try list.append(gpa, try parseResString(r));
    return list.toOwnedSlice(gpa);
}

/// `make_grid`: like range() but including `max_` (float accumulation).
pub const GridIterator = struct {
    x: f64,
    max: f64,
    step: f64,

    pub fn init(min_: f64, max_: f64, step: f64) GridIterator {
        return .{ .x = min_, .max = max_, .step = step };
    }

    pub fn next(self: *GridIterator) ?f64 {
        if (!(self.x <= self.max)) return null;
        const v = self.x;
        self.x += self.step;
        return v;
    }
};

test "parse residue strings" {
    const r = try parseResString("E:17");
    try std.testing.expectEqualStrings("E", r.chain);
    try std.testing.expectEqual(@as(i64, 17), r.resnum);
    try std.testing.expectEqualStrings(" ", r.inscode);
    const r2 = try parseResString("A:10B");
    try std.testing.expectEqualStrings("B", r2.inscode);
}
