//! Ported from propka/parameters.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! Holds parameters and settings that can be set in `propka.cfg`. The file
//! format consists of lines of `keyword value [value ...]`, blank lines, and
//! comment lines (introduced with `#`). The default parameter file shipped
//! with PROPKA is embedded at build time (`default_cfg`) and parsed at
//! runtime with the same, data-driven rules as upstream.

const std = @import("std");
const pm = @import("pymath.zig");
const Allocator = std.mem.Allocator;

pub const default_cfg = @embedFile("data/propka.cfg");

pub const NumberDict = std.StringArrayHashMapUnmanaged(f64);
pub const ListDict = std.StringArrayHashMapUnmanaged(std.ArrayList(f64));
pub const StringDict = std.StringArrayHashMapUnmanaged([]const u8);
pub const StringList = std.ArrayList([]const u8);

/// Interaction matrix (symmetric, string-valued: 'I', 'N', '-').
pub const InteractionMatrix = struct {
    ordered_keys: StringList = .empty,
    dictionary: std.StringArrayHashMapUnmanaged(StringDict) = .empty,

    pub fn add(self: *InteractionMatrix, gpa: Allocator, words: []const []const u8) !void {
        const new_group = words[0];
        try self.ordered_keys.append(gpa, new_group);
        const gop = try self.dictionary.getOrPut(gpa, new_group);
        if (!gop.found_existing) gop.value_ptr.* = .empty;
        for (self.ordered_keys.items, 0..) |group, i| {
            if (words.len > i + 1) {
                const value = words[i + 1];
                try self.dictionary.getPtr(group).?.put(gpa, new_group, value);
                try self.dictionary.getPtr(new_group).?.put(gpa, group, value);
            }
        }
    }

    pub fn getValue(self: *const InteractionMatrix, item1: ?[]const u8, item2: ?[]const u8) ?[]const u8 {
        const k1 = item1 orelse return null;
        const k2 = item2 orelse return null;
        const row = self.dictionary.getPtr(k1) orelse return null;
        return row.get(k2);
    }
};

/// Pairwise interaction matrix ([c1, c2] cutoffs with a default).
pub const PairwiseMatrix = struct {
    dictionary: std.StringArrayHashMapUnmanaged(std.StringArrayHashMapUnmanaged([2]f64)) = .empty,
    default: [2]f64 = .{ 0.0, 0.0 },

    pub fn add(self: *PairwiseMatrix, gpa: Allocator, words: []const []const u8) !void {
        if (words.len == 3 and std.mem.eql(u8, words[0], "default")) {
            self.default = .{ try pm.parseFloat(words[1]), try pm.parseFloat(words[2]) };
            return;
        }
        const value: [2]f64 = .{ try pm.parseFloat(words[2]), try pm.parseFloat(words[3]) };
        try self.insert(gpa, words[0], words[1], value);
        try self.insert(gpa, words[1], words[0], value);
    }

    fn insert(self: *PairwiseMatrix, gpa: Allocator, key1: []const u8, key2: []const u8, value: [2]f64) !void {
        const gop = try self.dictionary.getOrPut(gpa, key1);
        if (!gop.found_existing) gop.value_ptr.* = .empty;
        try gop.value_ptr.put(gpa, key2, value);
    }

    pub fn getValue(self: *const PairwiseMatrix, item1: ?[]const u8, item2: ?[]const u8) [2]f64 {
        const k1 = item1 orelse return self.default;
        const k2 = item2 orelse return self.default;
        const row = self.dictionary.getPtr(k1) orelse return self.default;
        return row.get(k2) orelse self.default;
    }
};

pub const Parameters = struct {
    arena: std.heap.ArenaAllocator,

    // MATRICES
    interaction_matrix: InteractionMatrix = .{},
    // PAIR_WISE_MATRICES
    sidechain_cutoffs: PairwiseMatrix = .{},
    // NUMBER_DICTIONARIES
    VanDerWaalsVolume: NumberDict = .empty,
    charge: NumberDict = .empty,
    model_pkas: NumberDict = .empty,
    ions: NumberDict = .empty,
    valence_electrons: NumberDict = .empty,
    custom_model_pkas: NumberDict = .empty,
    // LIST_DICTIONARIES
    backbone_NH_hydrogen_bond: ListDict = .empty,
    backbone_CO_hydrogen_bond: ListDict = .empty,
    // STRING_DICTIONARIES
    protein_group_mapping: StringDict = .empty,
    // STRING_LISTS
    ignore_residues: StringList = .empty,
    angular_dependent_sidechain_interactions: StringList = .empty,
    acid_list: StringList = .empty,
    base_list: StringList = .empty,
    exclude_sidechain_interactions: StringList = .empty,
    backbone_reorganisation_list: StringList = .empty,
    write_out_order: StringList = .empty,
    // DISTANCES
    desolv_cutoff: f64 = 20.0,
    buried_cutoff: f64 = 15.0,
    coulomb_cutoff1: f64 = 4.0,
    coulomb_cutoff2: f64 = 10.0,
    // STRINGS
    version: []const u8 = "VersionA",
    output_file_tag: []const u8 = "",
    ligand_typing: []const u8 = "groups",
    pH: []const u8 = "variable",
    reference: []const u8 = "neutral",
    // PARAMETERS
    Nmin: f64 = 280,
    Nmax: f64 = 560,
    desolvationSurfaceScalingFactor: f64 = 0.25,
    desolvationPrefactor: f64 = -13.0,
    desolvationAllowance: f64 = 0.0,
    coulomb_diel: f64 = 80.0,
    COO_HIS_exception: f64 = 1.60,
    OCO_HIS_exception: f64 = 1.60,
    CYS_HIS_exception: f64 = 1.60,
    CYS_CYS_exception: f64 = 3.60,
    min_ligand_model_pka: f64 = -10.0,
    max_ligand_model_pka: f64 = 20.0,
    coupling_max_number_of_bonds: f64 = 3,
    min_bond_distance_for_hydrogen_bonds: f64 = 4,
    shared_determinants: f64 = 0,
    common_charge_centre: f64 = 0,
    remove_penalised_group: f64 = 1,
    max_intrinsic_pka_diff: f64 = 2.0,
    min_interaction_energy: f64 = 0.5,
    max_free_energy_diff: f64 = 1.0,
    min_swap_pka_shift: f64 = 1.0,
    min_pka: f64 = 0.0,
    max_pka: f64 = 10.0,
    sidechain_interaction: f64 = 0.85,

    pub fn init(gpa: Allocator) Parameters {
        return .{ .arena = std.heap.ArenaAllocator.init(gpa) };
    }

    pub fn deinit(self: *Parameters) void {
        self.arena.deinit();
    }

    /// Parse a whole parameter file (like `read_parameter_file`).
    pub fn parseText(self: *Parameters, text: []const u8) !void {
        var it = std.mem.splitScalar(u8, text, '\n');
        while (it.next()) |line| try self.parseLine(line);
    }

    /// Load the default embedded `propka.cfg`.
    pub fn loadDefault(gpa: Allocator) !Parameters {
        var p = Parameters.init(gpa);
        errdefer p.deinit();
        try p.parseText(default_cfg);
        return p;
    }

    // squared_property equivalents (Python `x**2`)
    pub fn desolvCutoffSquared(self: *const Parameters) f64 {
        return pm.pyPow(self.desolv_cutoff, 2);
    }
    pub fn buriedCutoffSquared(self: *const Parameters) f64 {
        return pm.pyPow(self.buried_cutoff, 2);
    }
    pub fn coulombCutoff1Squared(self: *const Parameters) f64 {
        return pm.pyPow(self.coulomb_cutoff1, 2);
    }
    pub fn coulombCutoff2Squared(self: *const Parameters) f64 {
        return pm.pyPow(self.coulomb_cutoff2, 2);
    }

    pub fn inList(list: StringList, s: []const u8) bool {
        for (list.items) |item| if (std.mem.eql(u8, item, s)) return true;
        return false;
    }

    const Kind = enum { number_dict, list_dict, string_dict, string_list, string, matrix, pairwise, parameter };

    fn kindOf(key: []const u8) Kind {
        const map = std.StaticStringMap(Kind).initComptime(.{
            .{ "interaction_matrix", .matrix },
            .{ "sidechain_cutoffs", .pairwise },
            .{ "VanDerWaalsVolume", .number_dict },
            .{ "charge", .number_dict },
            .{ "model_pkas", .number_dict },
            .{ "ions", .number_dict },
            .{ "valence_electrons", .number_dict },
            .{ "custom_model_pkas", .number_dict },
            .{ "backbone_NH_hydrogen_bond", .list_dict },
            .{ "backbone_CO_hydrogen_bond", .list_dict },
            .{ "protein_group_mapping", .string_dict },
            .{ "ignore_residues", .string_list },
            .{ "angular_dependent_sidechain_interactions", .string_list },
            .{ "acid_list", .string_list },
            .{ "base_list", .string_list },
            .{ "exclude_sidechain_interactions", .string_list },
            .{ "backbone_reorganisation_list", .string_list },
            .{ "write_out_order", .string_list },
            .{ "version", .string },
            .{ "output_file_tag", .string },
            .{ "ligand_typing", .string },
            .{ "pH", .string },
            .{ "reference", .string },
        });
        return map.get(key) orelse .parameter;
    }

    /// Parse one parameter file line.
    pub fn parseLine(self: *Parameters, raw_line: []const u8) !void {
        const gpa = self.arena.allocator();
        var line = raw_line;
        if (std.mem.indexOfScalar(u8, line, '#')) |pos| line = line[0..pos];
        var words_buf: [64][]const u8 = undefined;
        var n: usize = 0;
        var it = std.mem.tokenizeAny(u8, line, " \t\r\n\x0b\x0c");
        while (it.next()) |w| {
            if (n >= words_buf.len) return error.TooManyWords;
            words_buf[n] = try gpa.dupe(u8, w);
            n += 1;
        }
        if (n == 0) return;
        const words = words_buf[0..n];
        switch (kindOf(words[0])) {
            .number_dict => {
                if (n != 3) return error.InvalidParameterLine;
                const d = self.numberDict(words[0]).?;
                try d.put(gpa, words[1], try pm.parseFloat(words[2]));
            },
            .string_dict => {
                if (n != 3) return error.InvalidParameterLine;
                try self.protein_group_mapping.put(gpa, words[1], words[2]);
            },
            .list_dict => {
                if (n <= 2) return error.InvalidParameterLine;
                const d = if (std.mem.eql(u8, words[0], "backbone_NH_hydrogen_bond")) &self.backbone_NH_hydrogen_bond else &self.backbone_CO_hydrogen_bond;
                const gop = try d.getOrPut(gpa, words[1]);
                if (!gop.found_existing) gop.value_ptr.* = .empty;
                for (words[2..]) |v| try gop.value_ptr.append(gpa, try pm.parseFloat(v));
            },
            .string_list => {
                if (n != 2) return error.InvalidParameterLine;
                try self.stringList(words[0]).?.append(gpa, words[1]);
            },
            .string => {
                if (n != 2) return error.InvalidParameterLine;
                const s = words[1];
                if (std.mem.eql(u8, words[0], "version")) self.version = s //
                else if (std.mem.eql(u8, words[0], "output_file_tag")) self.output_file_tag = s //
                else if (std.mem.eql(u8, words[0], "ligand_typing")) self.ligand_typing = s //
                else if (std.mem.eql(u8, words[0], "pH")) self.pH = s //
                else self.reference = s;
            },
            .matrix => try self.interaction_matrix.add(gpa, words[1..]),
            .pairwise => try self.sidechain_cutoffs.add(gpa, words[1..]),
            .parameter => {
                if (n != 2) return error.InvalidParameterLine;
                const value = try pm.parseFloat(words[1]);
                if (self.floatField(words[0])) |f| f.* = value;
                // Unknown keywords are accepted (Python setattr) but unused.
            },
        }
    }

    fn numberDict(self: *Parameters, key: []const u8) ?*NumberDict {
        inline for (.{ "VanDerWaalsVolume", "charge", "model_pkas", "ions", "valence_electrons", "custom_model_pkas" }) |name| {
            if (std.mem.eql(u8, key, name)) return &@field(self, name);
        }
        return null;
    }

    fn stringList(self: *Parameters, key: []const u8) ?*StringList {
        inline for (.{ "ignore_residues", "angular_dependent_sidechain_interactions", "acid_list", "base_list", "exclude_sidechain_interactions", "backbone_reorganisation_list", "write_out_order" }) |name| {
            if (std.mem.eql(u8, key, name)) return &@field(self, name);
        }
        return null;
    }

    fn floatField(self: *Parameters, key: []const u8) ?*f64 {
        const info = @typeInfo(Parameters).@"struct";
        inline for (info.field_names, info.field_types) |name, T| {
            if (T == f64 and std.mem.eql(u8, key, name)) return &@field(self, name);
        }
        return null;
    }
};

test "parse default cfg" {
    var p = try Parameters.loadDefault(std.testing.allocator);
    defer p.deinit();
    try std.testing.expectEqual(@as(f64, 3.80), p.model_pkas.get("ASP").?);
    try std.testing.expectEqualStrings("I", p.interaction_matrix.getValue("COO", "COO").?);
    try std.testing.expectEqualStrings("N", p.interaction_matrix.getValue("COO", "N+").?);
    try std.testing.expectEqualStrings("I", p.interaction_matrix.getValue("HIS", "COO").?);
    try std.testing.expectEqual(@as(f64, 1.85), p.sidechain_cutoffs.getValue("ARG", "COO")[0]);
    try std.testing.expectEqual(@as(f64, 3.0), p.sidechain_cutoffs.getValue("XXX", "COO")[0]);
    try std.testing.expectEqualStrings("ROH", p.protein_group_mapping.get("SER-OG").?);
    try std.testing.expectEqual(@as(usize, 20), p.write_out_order.items.len);
    try std.testing.expectEqual(@as(f64, 400.0), p.desolvCutoffSquared());
    try std.testing.expectEqual(@as(f64, 1.0), p.remove_penalised_group);
}
