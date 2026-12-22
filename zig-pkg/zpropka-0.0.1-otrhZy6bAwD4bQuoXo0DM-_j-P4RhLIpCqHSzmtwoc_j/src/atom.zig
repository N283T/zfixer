//! Ported from propka/atom.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! The `Atom` struct contains all atom information found in the PDB file.

const std = @import("std");
const pm = @import("pymath.zig");
const Allocator = std.mem.Allocator;
const Group = @import("group.zig").Group;
const ConformationContainer = @import("conformation_container.zig").ConformationContainer;

pub const AtomType = enum {
    /// Python default `''` (atoms created without a PDB line).
    none,
    atom,
    hetatm,
};

pub const Atom = struct {
    group: ?*Group = null,
    group_type: ?[]const u8 = null,
    cysteine_bridge: bool = false,
    conformation_container: ?*ConformationContainer = null,
    is_protonated: bool = false,
    steric_num_lone_pairs_set: bool = false,
    /// "N+", "C-" or null.
    terminal: ?[]const u8 = null,
    charge: f64 = 0.0,
    charge_set: bool = false,
    steric_number: i64 = 0,
    number_of_lone_pairs: i64 = 0,
    number_of_protons_to_add: i64 = 0,
    num_pi_elec_2_3_bonds: i64 = 0,
    num_pi_elec_conj_2_3_bonds: i64 = 0,
    groups_extracted: bool = false,

    // PDB attributes
    name: []const u8 = "",
    numb: i64 = 0,
    x: f64 = 0.0,
    y: f64 = 0.0,
    z: f64 = 0.0,
    res_num: i64 = 0,
    res_name: []const u8 = "",
    chain_id: []const u8 = "A",
    type: AtomType = .none,
    occ: []const u8 = "1.0",
    beta: []const u8 = "0.0",
    element: []const u8 = "",
    icode: []const u8 = "",

    // ligand atom types
    sybyl_type: []const u8 = "",
    sybyl_assigned: bool = false,

    bonded_atoms: std.ArrayList(*Atom) = .empty,
    residue_label: []const u8 = "",

    /// `Atom(line=...)`: parse a PDB ATOM/HETATM line.
    pub fn fromPdbLine(gpa: Allocator, line: []const u8) !*Atom {
        const a = try gpa.create(Atom);
        a.* = .{};
        a.name = try gpa.dupe(u8, pm.strip(pm.slice(line, 12, 16)));
        a.numb = decodeNumb(pm.slice(line, 6, 11));
        a.x = try pm.parseFloat(pm.slice(line, 30, 38));
        a.y = try pm.parseFloat(pm.slice(line, 38, 46));
        a.z = try pm.parseFloat(pm.slice(line, 46, 54));
        a.res_num = try pm.parseInt(pm.slice(line, 22, 26));
        a.res_name = try padRightAlloc(gpa, pm.strip(pm.slice(line, 17, 20)), 3);
        const chain = pm.strip(pm.slice(line, 21, 22));
        a.chain_id = if (chain.len == 0) "_" else try gpa.dupe(u8, chain);
        const tag = pm.strip(pm.slice(line, 0, 6));
        a.type = if (std.ascii.eqlIgnoreCase(tag, "HETATM")) .hetatm else .atom;
        if (isDnaResName(a.res_name)) a.type = .hetatm;
        a.occ = try gpa.dupe(u8, pm.strip(pm.slice(line, 55, 60)));
        a.beta = try gpa.dupe(u8, pm.strip(pm.slice(line, 60, 66)));
        a.icode = try gpa.dupe(u8, pm.slice(line, 26, 27));
        // Set the element using the position of the name in the pdb file
        var elem = std.mem.trim(u8, pm.strip(pm.slice(line, 12, 14)), "0123456789");
        if (a.name.len == 4 and elem.len > 0) elem = elem[0..1];
        if (elem.len == 2) {
            a.element = try gpa.print("{c}{c}", .{ elem[0], std.ascii.toLower(elem[1]) });
        } else {
            a.element = try gpa.dupe(u8, elem);
        }
        a.residue_label = try makeResidueLabel(gpa, a.name, a.res_num, a.chain_id, false);
        return a;
    }

    pub fn isDnaResName(res_name: []const u8) bool {
        inline for (.{ "DA ", "DC ", "DG ", "DT " }) |n| {
            if (std.mem.eql(u8, res_name, n)) return true;
        }
        return false;
    }

    pub fn setGroupType(self: *Atom, type_: []const u8) void {
        self.group_type = type_;
    }

    pub fn countBondedElements(self: *const Atom, element: []const u8) usize {
        var n: usize = 0;
        for (self.bonded_atoms.items) |b| {
            if (std.mem.eql(u8, b.element, element)) n += 1;
        }
        return n;
    }

    /// Bonded atoms with the given element (new list).
    pub fn getBondedElements(self: *const Atom, gpa: Allocator, element: []const u8) !std.ArrayList(*Atom) {
        var res: std.ArrayList(*Atom) = .empty;
        for (self.bonded_atoms.items) |b| {
            if (std.mem.eql(u8, b.element, element)) try res.append(gpa, b);
        }
        return res;
    }

    pub fn getBondedHeavyAtoms(self: *const Atom, gpa: Allocator) !std.ArrayList(*Atom) {
        var res: std.ArrayList(*Atom) = .empty;
        for (self.bonded_atoms.items) |b| {
            if (!std.mem.eql(u8, b.element, "H")) try res.append(gpa, b);
        }
        return res;
    }

    pub fn countBondedHeavyAtoms(self: *const Atom) usize {
        var n: usize = 0;
        for (self.bonded_atoms.items) |b| {
            if (!std.mem.eql(u8, b.element, "H")) n += 1;
        }
        return n;
    }

    /// Check if `other` is found within `max_bonds` bonds of self.
    pub fn isAtomWithinBondDistance(self: *const Atom, other: *const Atom, max_bonds: i64, cur_bond: i64) bool {
        for (self.bonded_atoms.items) |ba| {
            if (ba == other) return true;
            if (max_bonds > cur_bond) {
                if (ba.isAtomWithinBondDistance(other, max_bonds, cur_bond + 1)) return true;
            }
        }
        return false;
    }

    /// `make_copy`: copy of the PDB attributes of this atom.
    pub fn makeCopy(self: *const Atom, gpa: Allocator) !*Atom {
        const a = try gpa.create(Atom);
        a.* = .{};
        a.type = self.type;
        a.numb = self.numb;
        a.name = self.name;
        a.element = self.element;
        a.res_name = self.res_name;
        a.res_num = self.res_num;
        a.chain_id = self.chain_id;
        a.x = self.x;
        a.y = self.y;
        a.z = self.z;
        a.occ = self.occ;
        a.beta = self.beta;
        a.terminal = self.terminal;
        a.residue_label = self.residue_label;
        a.icode = self.icode;
        return a;
    }

    pub fn isElement(self: *const Atom, e: []const u8) bool {
        return std.mem.eql(u8, self.element, e);
    }

    pub fn isName(self: *const Atom, n: []const u8) bool {
        return std.mem.eql(u8, self.name, n);
    }
};

/// `"{name:3s}{res_num:>4d}{chain_id:>2s}"` (`left` selects `{:<3s}`, which
/// formats identically for strings).
pub fn makeResidueLabel(gpa: Allocator, name: []const u8, res_num: i64, chain_id: []const u8, left: bool) ![]const u8 {
    _ = left;
    var aw: std.Io.Writer.Allocating = .init(gpa);
    try pm.padRight(&aw.writer, name, 3);
    try pm.writeInt(&aw.writer, res_num, 4);
    try pm.padLeft(&aw.writer, chain_id, 2);
    return aw.toOwnedSlice();
}

pub fn padRightAlloc(gpa: Allocator, s: []const u8, width: usize) ![]const u8 {
    var aw: std.Io.Writer.Allocating = .init(gpa);
    try pm.padRight(&aw.writer, s, width);
    return aw.toOwnedSlice();
}

/// Atom serial number. Only used for bookkeeping (atoms are renumbered
/// after sorting), so non-decimal (hybrid-36) serials are mapped to 0.
fn decodeNumb(field: []const u8) i64 {
    return std.fmt.parseInt(i64, pm.strip(field), 10) catch 0;
}

test "parse pdb line" {
    var arena = std.heap.ArenaAllocator.init(std.testing.allocator);
    defer arena.deinit();
    const a = try Atom.fromPdbLine(arena.allocator(), "ATOM     22  NH1 ARG F  76     -85.741 -30.031 273.573  1.00  0.00           N1+");
    try std.testing.expectEqualStrings("NH1", a.name);
    try std.testing.expectEqualStrings("N", a.element);
    try std.testing.expectEqualStrings("ARG", a.res_name);
    try std.testing.expectEqual(@as(i64, 76), a.res_num);
    try std.testing.expectEqualStrings("NH1  76 F", a.residue_label);
    const c = try Atom.fromPdbLine(arena.allocator(), "HETATM 1000 CA    CA A 301      -1.000   2.000   3.000  1.00  0.00          CA");
    try std.testing.expectEqualStrings("Ca", c.element);
    try std.testing.expect(c.type == .hetatm);
}
