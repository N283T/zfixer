//! Ported from propka/protonate.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! Protonates atoms using VSEPR theory.

const std = @import("std");
const pm = @import("pymath.zig");
const Allocator = std.mem.Allocator;
const Atom = @import("atom.zig").Atom;
const atom_mod = @import("atom.zig");
const va = @import("vector_algebra.zig");
const Vector = va.Vector;

const valence_table = [_]struct { []const u8, i64 }{
    .{ "H", 1 },  .{ "He", 2 }, .{ "Li", 1 }, .{ "Be", 2 }, .{ "B", 3 },  .{ "C", 4 },  .{ "N", 5 },
    .{ "O", 6 },  .{ "F", 7 },  .{ "Ne", 8 }, .{ "Na", 1 }, .{ "Mg", 2 }, .{ "Al", 3 }, .{ "Si", 4 },
    .{ "P", 5 },  .{ "S", 6 },  .{ "Cl", 7 }, .{ "Ar", 8 }, .{ "K", 1 },  .{ "Ca", 2 }, .{ "Sc", 2 },
    .{ "Ti", 2 }, .{ "V", 2 },  .{ "Cr", 1 }, .{ "Mn", 2 }, .{ "Fe", 2 }, .{ "Co", 2 }, .{ "Ni", 2 },
    .{ "Cu", 1 }, .{ "Zn", 2 }, .{ "Ga", 3 }, .{ "Ge", 4 }, .{ "As", 5 }, .{ "Se", 6 }, .{ "Br", 7 },
    .{ "Kr", 8 }, .{ "Rb", 1 }, .{ "Sr", 2 }, .{ "Y", 2 },  .{ "Zr", 2 }, .{ "Nb", 1 }, .{ "Mo", 1 },
    .{ "Tc", 2 }, .{ "Ru", 1 }, .{ "Rh", 1 }, .{ "Pd", 8 }, .{ "Ag", 1 }, .{ "Cd", 2 }, .{ "In", 3 },
    .{ "Sn", 4 }, .{ "Sb", 5 }, .{ "Te", 6 }, .{ "I", 7 },  .{ "Xe", 8 }, .{ "Cs", 1 }, .{ "Ba", 2 },
    .{ "La", 2 }, .{ "Ce", 2 }, .{ "Pr", 2 }, .{ "Nd", 2 }, .{ "Pm", 2 }, .{ "Sm", 2 }, .{ "Eu", 2 },
    .{ "Gd", 2 }, .{ "Tb", 2 }, .{ "Dy", 2 }, .{ "Ho", 2 }, .{ "Er", 2 }, .{ "Tm", 2 }, .{ "Yb", 2 },
    .{ "Lu", 2 }, .{ "Hf", 2 }, .{ "Ta", 2 }, .{ "W", 2 },  .{ "Re", 2 }, .{ "Os", 2 }, .{ "Ir", 2 },
    .{ "Pt", 1 }, .{ "Au", 1 }, .{ "Hg", 2 }, .{ "Tl", 3 }, .{ "Pb", 4 }, .{ "Bi", 5 }, .{ "Po", 6 },
    .{ "At", 7 }, .{ "Rn", 8 }, .{ "Fr", 1 }, .{ "Ra", 2 }, .{ "Ac", 2 }, .{ "Th", 2 }, .{ "Pa", 2 },
    .{ "U", 2 },  .{ "Np", 2 }, .{ "Pu", 2 }, .{ "Am", 2 }, .{ "Cm", 2 }, .{ "Bk", 2 }, .{ "Cf", 2 },
    .{ "Es", 2 }, .{ "Fm", 2 }, .{ "Md", 2 }, .{ "No", 2 }, .{ "Lr", 3 }, .{ "Rf", 2 }, .{ "Db", 2 },
    .{ "Sg", 2 }, .{ "Bh", 2 }, .{ "Hs", 2 }, .{ "Mt", 2 }, .{ "Ds", 2 }, .{ "Rg", 2 }, .{ "Cn", 2 },
    .{ "Nh", 3 }, .{ "Fl", 4 }, .{ "Mc", 5 }, .{ "Lv", 6 }, .{ "Ts", 7 }, .{ "Og", 8 }, .{ "Uue", 1 },
};

const standard_charges = std.StaticStringMap(f64).initComptime(.{
    .{ "ARG-NH1", 1.0 }, .{ "ASP-OD2", -1.0 }, .{ "GLU-OE2", -1.0 }, .{ "HIS-ND1", 1.0 },
    .{ "LYS-NZ", 1.0 },  .{ "N+", 1.0 },       .{ "C-", -1.0 },
});

const sybyl_charges = std.StaticStringMap(f64).initComptime(.{
    .{ "N.pl3", 1 }, .{ "N.3", 1 }, .{ "N.4", 1 }, .{ "N.ar", 1 }, .{ "O.co2-", 1 },
});

const bond_lengths = std.StaticStringMap(f64).initComptime(.{
    .{ "C", 1.09 },  .{ "N", 1.01 }, .{ "O", 0.96 }, .{ "F", 0.92 }, .{ "Cl", 1.27 },
    .{ "Br", 1.41 }, .{ "I", 1.61 }, .{ "S", 1.35 },
});

pub const Protonate = struct {
    gpa: Allocator,
    valence_electrons: std.StringHashMapUnmanaged(i64) = .empty,

    pub fn init(gpa: Allocator) !Protonate {
        var p: Protonate = .{ .gpa = gpa };
        for (valence_table) |e| try p.valence_electrons.put(gpa, e[0], e[1]);
        return p;
    }

    fn valence(self: *Protonate, element: []const u8) !i64 {
        if (self.valence_electrons.get(element)) |v| return v;
        // Unknown valence electron count: PROPKA uses 4 (and warns).
        try self.valence_electrons.put(self.gpa, element, 4);
        return 4;
    }

    pub fn setCharge(self: *Protonate, atom: *Atom) !void {
        if (atom.type == .atom) {
            var buf: [64]u8 = undefined;
            var key: []const u8 = std.fmt.bufPrint(&buf, "{s}-{s}", .{ atom.res_name, atom.name }) catch "";
            if (atom.res_name.len < 3) {
                var w: std.Io.Writer = .fixed(&buf);
                try pm.padRight(&w, atom.res_name, 3);
                try w.print("-{s}", .{atom.name});
                key = w.buffered();
            }
            if (atom.terminal) |t| key = t;
            if (standard_charges.get(key)) |c| {
                atom.charge = c;
                atom.charge_set = true;
            }
        } else if (atom.type == .hetatm) {
            if (sybyl_charges.get(atom.sybyl_type)) |c| {
                atom.charge = c;
                atom.sybyl_type = try std.mem.replaceOwned(u8, self.gpa, atom.sybyl_type, "-", "");
                atom.charge_set = true;
            }
        }
    }

    pub fn protonateAtom(self: *Protonate, atom: *Atom) !void {
        if (atom.is_protonated) return;
        if (atom.isElement("H")) return;
        try self.setCharge(atom);
        try self.setNumberOfProtonsToAdd(atom);
        try self.setStericNumberAndLonePairs(atom);
        try self.addProtons(atom);
        atom.is_protonated = true;
    }

    fn setNumberOfProtonsToAdd(self: *Protonate, atom: *Atom) !void {
        atom.number_of_protons_to_add = 8;
        atom.number_of_protons_to_add -= try self.valence(atom.element);
        atom.number_of_protons_to_add -= @intCast(atom.bonded_atoms.items.len);
        atom.number_of_protons_to_add -= atom.num_pi_elec_2_3_bonds;
        atom.number_of_protons_to_add += @as(i64, @intFromFloat(@trunc(atom.charge)));
    }

    pub fn setStericNumberAndLonePairs(self: *Protonate, atom: *Atom) !void {
        if (atom.steric_num_lone_pairs_set) return;
        atom.steric_number = 0;
        atom.steric_number += try self.valence(atom.element);
        atom.steric_number += @intCast(atom.bonded_atoms.items.len);
        atom.steric_number += atom.number_of_protons_to_add;
        atom.steric_number -= atom.num_pi_elec_2_3_bonds;
        atom.steric_number -= atom.num_pi_elec_conj_2_3_bonds;
        atom.steric_number += 0;
        const sn: f64 = @floatFromInt(atom.steric_number);
        atom.steric_number = @intFromFloat(@floor((sn - atom.charge) / 2.0));
        atom.number_of_lone_pairs = atom.steric_number - @as(i64, @intCast(atom.bonded_atoms.items.len)) - atom.number_of_protons_to_add;
        atom.steric_num_lone_pairs_set = true;
    }

    fn addProtons(self: *Protonate, atom: *Atom) !void {
        switch (atom.steric_number) {
            4 => try self.tetrahedral(atom),
            3 => try self.trigonal(atom),
            else => {}, // PROPKA warns: no method for this steric number
        }
    }

    fn nb(atom: *Atom) usize {
        return atom.bonded_atoms.items.len;
    }

    fn trigonal(self: *Protonate, atom: *Atom) !void {
        const rot_angle = pm.pyRadians(120.0);
        const cvec = Vector.fromPoint(atom);
        // 1 bond
        if (nb(atom) == 1 and atom.number_of_protons_to_add > 0) {
            var avec = Vector.between(atom, atom.bonded_atoms.items[0]);
            const b0 = atom.bonded_atoms.items[0];
            try self.setStericNumberAndLonePairs(b0);
            var axis: Vector = undefined;
            if (b0.steric_number == 3 and b0.bonded_atoms.items.len > 1) {
                var other: [64]usize = undefined;
                var n_other: usize = 0;
                for (b0.bonded_atoms.items, 0..) |ba, i| {
                    if (ba != atom and n_other < other.len) {
                        other[n_other] = i;
                        n_other += 1;
                    }
                }
                const vec1 = Vector.between(atom, b0);
                const vec2 = Vector.between(b0, b0.bonded_atoms.items[other[0]]);
                axis = vec1.cross(vec2);
                if (n_other > 1) {
                    const vec3 = Vector.between(b0, b0.bonded_atoms.items[other[1]]);
                    const axis2 = vec1.cross(vec3);
                    if (axis.dot(axis2) > 0) {
                        axis = axis.add(axis2);
                    } else {
                        axis = axis.sub(axis2);
                    }
                }
            } else {
                axis = avec.orthogonal();
            }
            avec = va.rotateVectorAroundAnAxis(rot_angle, axis, avec);
            avec = setBondDistance(avec, atom.element);
            try self.addProton(atom, cvec.add(avec));
        }
        // 2 bonds
        if (nb(atom) == 2 and atom.number_of_protons_to_add > 0) {
            const avec1 = Vector.between(atom, atom.bonded_atoms.items[0]).rescale(1.0);
            const avec2 = Vector.between(atom, atom.bonded_atoms.items[1]).rescale(1.0);
            var new_a = avec1.neg().sub(avec2);
            new_a = setBondDistance(new_a, atom.element);
            try self.addProton(atom, cvec.add(new_a));
        }
    }

    fn tetrahedral(self: *Protonate, atom: *Atom) !void {
        const rot_angle = pm.pyRadians(109.5);
        const cvec = Vector.fromPoint(atom);
        // 1 bond
        if (nb(atom) == 1 and atom.number_of_protons_to_add > 0) {
            var avec = Vector.between(atom, atom.bonded_atoms.items[0]);
            const axis = avec.orthogonal();
            avec = va.rotateVectorAroundAnAxis(rot_angle, axis, avec);
            avec = setBondDistance(avec, atom.element);
            try self.addProton(atom, cvec.add(avec));
        }
        // 2 bonds
        if (nb(atom) == 2 and atom.number_of_protons_to_add > 0) {
            const avec1 = Vector.between(atom, atom.bonded_atoms.items[0]).rescale(1.0);
            const avec2 = Vector.between(atom, atom.bonded_atoms.items[1]).rescale(1.0);
            const axis = avec1.add(avec2);
            var new_a = va.rotateVectorAroundAnAxis(pm.pyRadians(90), axis, avec1.neg());
            new_a = setBondDistance(new_a, atom.element);
            try self.addProton(atom, cvec.add(new_a));
        }
        // 3 bonds
        if (nb(atom) == 3 and atom.number_of_protons_to_add > 0) {
            const avec1 = Vector.between(atom, atom.bonded_atoms.items[0]).rescale(1.0);
            const avec2 = Vector.between(atom, atom.bonded_atoms.items[1]).rescale(1.0);
            const avec3 = Vector.between(atom, atom.bonded_atoms.items[2]).rescale(1.0);
            var new_a = avec1.neg().sub(avec2).sub(avec3);
            new_a = setBondDistance(new_a, atom.element);
            try self.addProton(atom, cvec.add(new_a));
        }
    }

    fn hName(self: *Protonate, atom: *const Atom, idx: ?usize) ![]const u8 {
        const rest = if (atom.name.len > 0) atom.name[1..] else "";
        if (idx) |i| return self.gpa.print("H{s}{d}", .{ rest, i });
        return self.gpa.print("H{s}", .{rest});
    }

    /// Add a proton to an atom at a specific position.
    fn addProton(self: *Protonate, atom: *Atom, position: Vector) !void {
        const gpa = self.gpa;
        const new_h = try gpa.create(Atom);
        new_h.* = .{};
        new_h.name = try self.hName(atom, null);
        new_h.res_name = atom.res_name;
        new_h.chain_id = atom.chain_id;
        new_h.res_num = atom.res_num;
        // round off to three decimal points to avoid round-off differences
        new_h.x = pm.pyRound(position.x, 3);
        new_h.y = pm.pyRound(position.y, 3);
        new_h.z = pm.pyRound(position.z, 3);
        new_h.element = "H";
        new_h.type = atom.type;
        try new_h.bonded_atoms.append(gpa, atom);
        new_h.charge = 0;
        new_h.steric_number = 0;
        new_h.number_of_lone_pairs = 0;
        new_h.number_of_protons_to_add = 0;
        new_h.num_pi_elec_2_3_bonds = 0;
        try atom.bonded_atoms.append(gpa, new_h);
        atom.number_of_protons_to_add -= 1;
        try atom.conformation_container.?.addAtom(new_h);
        new_h.residue_label = try atom_mod.makeResidueLabel(gpa, new_h.name, new_h.res_num, new_h.chain_id, true);
        const no_protons = atom.countBondedElements("H");
        if (no_protons > 1) {
            var i: usize = 1;
            for (atom.bonded_atoms.items) |proton| {
                if (!proton.isElement("H")) continue;
                proton.name = try self.hName(atom, i);
                proton.residue_label = try atom_mod.makeResidueLabel(gpa, proton.name, proton.res_num, proton.chain_id, true);
                i += 1;
            }
        }
    }
};

fn setBondDistance(bvec: Vector, element: []const u8) Vector {
    const dist = bond_lengths.get(element) orelse 1.0;
    return bvec.rescale(dist);
}
