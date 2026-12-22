//! Ported from propka/ligand.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! Ligand atom typing: assigns SYBYL atom types to (HETATM) atoms.

const std = @import("std");
const Allocator = std.mem.Allocator;
const Atom = @import("atom.zig").Atom;
const calc = @import("calculations.zig");
const Vector = @import("vector_algebra.zig").Vector;

pub const MAX_C_DOUBLE_BOND: f64 = 1.3;
pub const MAX_C_TRIPLE_BOND: f64 = 1.2;
pub const MAX_C_DOUBLE_BOND_SQUARED: f64 = MAX_C_DOUBLE_BOND * MAX_C_DOUBLE_BOND;
pub const MAX_C_TRIPLE_BOND_SQUARED: f64 = MAX_C_TRIPLE_BOND * MAX_C_TRIPLE_BOND;
pub const PLANARITY_MARGIN: f64 = 0.20;

fn eql(a: []const u8, b: []const u8) bool {
    return std.mem.eql(u8, a, b);
}

/// Assign Sybyl type to atom.
pub fn assignSybylType(gpa: Allocator, atom: *Atom) !void {
    if (atom.sybyl_assigned) return;
    const ring_atoms = try isRingMember(gpa, atom);
    const aromatic = isAromaticRing(ring_atoms);
    const planar = isPlanar(atom);
    const bonded = atom.bonded_atoms.items;
    // Aromatic carbon/nitrogen
    if (aromatic) {
        for (ring_atoms) |ra| {
            if (ra.isElement("C") or ra.isElement("N")) {
                setType(ra, try gpa.print("{s}.ar", .{ra.element}));
            }
        }
        return;
    }
    // check for amide
    if (atom.isElement("O") or atom.isElement("N") or atom.isElement("C")) {
        var o_atom: ?*Atom = null;
        var n_atom: ?*Atom = null;
        var c_atom: ?*Atom = null;
        if (atom.isElement("O") or atom.isElement("N")) {
            for (bonded) |be| {
                if (!be.isElement("C")) continue;
                for (be.bonded_atoms.items) |ba| {
                    if (ba.isElement("N") and atom.isElement("O")) {
                        o_atom = atom;
                        c_atom = be;
                        n_atom = ba;
                    } else if (ba.isElement("O") and atom.isElement("N")) {
                        n_atom = atom;
                        c_atom = be;
                        o_atom = ba;
                    }
                }
            }
        }
        if (atom.isElement("C")) {
            var ns: ?*Atom = null;
            var os: ?*Atom = null;
            const nn = atom.countBondedElements("N");
            const no = atom.countBondedElements("O");
            for (bonded) |b| {
                if (b.isElement("N") and ns == null) ns = b;
                if (b.isElement("O") and os == null) os = b;
            }
            if (nn == 1 and no == 1) {
                c_atom = atom;
                n_atom = ns;
                o_atom = os;
            }
        }
        if (c_atom != null and n_atom != null and o_atom != null) {
            const n = n_atom.?;
            if (!isAromaticRing(try isRingMember(gpa, n)) and n.countBondedHeavyAtoms() == 2) {
                setType(n, "N.am");
                setType(c_atom.?, "C.2");
                setType(o_atom.?, "O.2");
                return;
            }
        }
    }
    if (atom.isElement("C")) {
        // check for carboxyl
        if (bonded.len == 3 and countElem(bonded, "O") == 2) {
            const index1 = indexElem(bonded, "O", 0).?;
            const index2 = indexElem(bonded, "O", index1 + 1).?;
            if (bonded[index1].bonded_atoms.items.len == 1 and bonded[index2].bonded_atoms.items.len == 1) {
                setType(bonded[index1], "O.co2-");
                setType(bonded[index2], "O.co2");
                setType(atom, "C.2");
                return;
            }
        }
        // sp carbon
        if (bonded.len <= 2) {
            for (bonded) |ba| {
                if (calc.squaredDistance(atom, ba) < MAX_C_TRIPLE_BOND_SQUARED) {
                    setType(atom, "C.1");
                    setType(ba, try gpa.print("{s}.1", .{ba.element}));
                }
            }
            if (atom.sybyl_assigned) return;
        }
        // sp2 carbon
        if (planar) {
            setType(atom, "C.2");
            // check for N.pl3
            for (bonded) |ba| {
                if (ba.isElement("N")) {
                    if (ba.bonded_atoms.items.len < 3 or isPlanar(ba)) {
                        setType(ba, "N.pl3");
                    }
                }
            }
            return;
        }
        // sp3 carbon
        setType(atom, "C.3");
        return;
    }
    // Nitrogen
    if (atom.isElement("N")) {
        if (bonded.len == 1) {
            if (isPlanar(bonded[0])) {
                setType(atom, "N.pl3");
                return;
            }
        }
        if (planar) {
            setType(atom, "N.pl3");
            return;
        }
        setType(atom, "N.3");
        return;
    }
    // Oxygen
    if (atom.isElement("O")) {
        setType(atom, "O.3");
        if (bonded.len == 1) {
            // check for carboxyl
            if (bonded[0].isElement("C")) {
                const the_carbon = bonded[0];
                if (the_carbon.bonded_atoms.items.len == 3 and the_carbon.countBondedElements("O") == 2) {
                    var oxys: [2]*Atom = undefined;
                    var k: usize = 0;
                    for (the_carbon.bonded_atoms.items) |b| {
                        if (b.isElement("O")) {
                            oxys[k] = b;
                            k += 1;
                        }
                    }
                    if (oxys[0].bonded_atoms.items.len == 1 and oxys[1].bonded_atoms.items.len == 1) {
                        setType(oxys[0], "O.co2-");
                        setType(oxys[1], "O.co2");
                        setType(the_carbon, "C.2");
                        return;
                    }
                }
            }
            // check for X=O
            if (calc.squaredDistance(atom, bonded[0]) < MAX_C_DOUBLE_BOND_SQUARED) {
                setType(atom, "O.2");
                if (bonded[0].isElement("C")) setType(bonded[0], "C.2");
            }
        }
        return;
    }
    // Sulphur
    if (atom.isElement("S")) {
        // check for SO2
        if (countElem(bonded, "O") == 2) {
            const index1 = indexElem(bonded, "O", 0).?;
            const index2 = indexElem(bonded, "O", index1 + 1).?;
            setType(bonded[index1], "O.2");
            setType(bonded[index2], "O.2");
            setType(atom, "S.o2");
            return;
        }
        // check for SO4
        if (countElem(bonded, "O") == 4) {
            var no_o2: usize = 0;
            for (bonded) |b| {
                if (b.bonded_atoms.items.len == 1 and no_o2 < 2) {
                    setType(b, "O.2");
                    no_o2 += 1;
                } else {
                    setType(b, "O.3");
                }
            }
        }
        setType(atom, "S.3");
        return;
    }
    // Phosphorus
    if (atom.isElement("P")) {
        setType(atom, "P.3");
        for (bonded) |b| {
            if (b.isElement("O")) setType(b, "O.3");
        }
        return;
    }
    setType(atom, try capitalize(gpa, atom.element));
}

fn capitalize(gpa: Allocator, s: []const u8) ![]const u8 {
    const out = try gpa.alloc(u8, s.len);
    for (s, 0..) |c, i| out[i] = if (i == 0) std.ascii.toUpper(c) else std.ascii.toLower(c);
    return out;
}

fn countElem(atoms: []const *Atom, e: []const u8) usize {
    var n: usize = 0;
    for (atoms) |a| {
        if (a.isElement(e)) n += 1;
    }
    return n;
}

fn indexElem(atoms: []const *Atom, e: []const u8, start: usize) ?usize {
    var i = start;
    while (i < atoms.len) : (i += 1) {
        if (atoms[i].isElement(e)) return i;
    }
    return null;
}

/// Determine if atom is a member of a ring; returns the ring atoms.
pub fn isRingMember(gpa: Allocator, atom: *Atom) ![]*Atom {
    var path: [16]*Atom = undefined;
    return identifyRing(gpa, atom, atom, 0, &path, 0);
}

fn identifyRing(gpa: Allocator, this_atom: *Atom, original_atom: *Atom, number_in: usize, path: *[16]*Atom, path_len: usize) ![]*Atom {
    const number = number_in + 1;
    path[path_len] = this_atom;
    const plen = path_len + 1;
    var return_atoms: []*Atom = &.{};
    if (number > 10) return return_atoms;
    for (this_atom.bonded_atoms.items) |a| {
        if (a.isElement("H")) continue; // get_bonded_heavy_atoms()
        if (a == original_atom and number > 2) {
            return gpa.dupe(*Atom, path[0..plen]);
        }
        var seen = false;
        for (path[0..plen]) |p| {
            if (p == a) {
                seen = true;
                break;
            }
        }
        if (!seen) {
            const these = try identifyRing(gpa, a, original_atom, number, path, plen);
            if (these.len > 0) {
                if (return_atoms.len > these.len or return_atoms.len == 0) {
                    return_atoms = these;
                }
            }
        }
    }
    return return_atoms;
}

pub fn setType(atom: *Atom, type_: []const u8) void {
    atom.sybyl_type = type_;
    atom.sybyl_assigned = true;
}

/// Finds out if atom forms a plane together with its bonded atoms.
pub fn isPlanar(atom: *Atom) bool {
    var buf: [64]*Atom = undefined;
    const n = @min(atom.bonded_atoms.items.len + 1, buf.len);
    buf[0] = atom;
    for (atom.bonded_atoms.items[0 .. n - 1], 1..) |b, i| buf[i] = b;
    return areAtomsPlanar(buf[0..n]);
}

pub fn areAtomsPlanar(atoms: []const *Atom) bool {
    if (atoms.len == 0) return false;
    if (atoms.len < 4) return false;
    const vec1 = Vector.between(atoms[0], atoms[1]);
    const vec2 = Vector.between(atoms[0], atoms[2]);
    const norm = vec1.cross(vec2).rescale(1.0);
    const margin = PLANARITY_MARGIN;
    for (atoms[3..]) |a| {
        const vec = Vector.between(atoms[0], a).rescale(1.0);
        if (@abs(vec.dot(norm)) > margin) return false;
    }
    return true;
}

pub fn isAromaticRing(atoms: []const *Atom) bool {
    if (atoms.len < 5) return false;
    var buf: [16]*Atom = undefined;
    for (0..atoms.len) |i| {
        // atoms[i:] + atoms[:i]
        var k: usize = 0;
        for (atoms[i..]) |a| {
            buf[k] = a;
            k += 1;
        }
        for (atoms[0..i]) |a| {
            buf[k] = a;
            k += 1;
        }
        if (!areAtomsPlanar(buf[0..k])) return false;
    }
    return true;
}
