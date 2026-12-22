//! Ported from propka/bonds.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! Distance-based bond detection (spatial boxes) and pi-electron tables.
//! Only the code paths used by PROPKA's default `VersionA` pipeline are
//! ported (`find_bonds_for_molecules_using_boxes`,
//! `add_pi_electron_information`); the residue-template based bonding
//! (`protein_bonds.json`) is unused upstream and therefore omitted.

const std = @import("std");
const Allocator = std.mem.Allocator;
const Atom = @import("atom.zig").Atom;
const calc = @import("calculations.zig");
const pm = @import("pymath.zig");

pub const DISULFIDE_DISTANCE: f64 = 2.5;
pub const FLUORIDE_DISTANCE: f64 = 1.7;
pub const HYDROGEN_DISTANCE: f64 = 1.5;
pub const DEFAULT_DISTANCE: f64 = 2.0;
pub const BOX_SIZE: f64 = 2.5;

const num_pi_elec_bonds_backbone = std.StaticStringMap(i64).initComptime(.{ .{ "C", 1 }, .{ "O", 1 } });
const num_pi_elec_conj_bonds_backbone = std.StaticStringMap(i64).initComptime(.{.{ "N", 1 }});
const num_pi_elec_bonds_sidechains = std.StaticStringMap(i64).initComptime(.{
    .{ "ARG-CZ", 1 },  .{ "ARG-NH1", 1 }, .{ "ASN-OD1", 1 }, .{ "ASN-CG", 1 },
    .{ "ASP-OD1", 1 }, .{ "ASP-CG", 1 },  .{ "GLU-OE1", 1 }, .{ "GLU-CD", 1 },
    .{ "GLN-OE1", 1 }, .{ "GLN-CD", 1 },  .{ "HIS-CG", 1 },  .{ "HIS-CD2", 1 },
    .{ "HIS-ND1", 1 }, .{ "HIS-CE1", 1 }, .{ "PHE-CG", 1 },  .{ "PHE-CD1", 1 },
    .{ "PHE-CE1", 1 }, .{ "PHE-CZ", 1 },  .{ "PHE-CE2", 1 }, .{ "PHE-CD2", 1 },
    .{ "TRP-CG", 1 },  .{ "TRP-CD1", 1 }, .{ "TRP-CE2", 1 }, .{ "TRP-CD2", 1 },
    .{ "TRP-CE3", 1 }, .{ "TRP-CZ3", 1 }, .{ "TRP-CH2", 1 }, .{ "TRP-CZ2", 1 },
    .{ "TYR-CG", 1 },  .{ "TYR-CD1", 1 }, .{ "TYR-CE1", 1 }, .{ "TYR-CZ", 1 },
    .{ "TYR-CE2", 1 }, .{ "TYR-CD2", 1 },
});
const num_pi_elec_conj_bonds_sidechains = std.StaticStringMap(i64).initComptime(.{
    .{ "ARG-NE", 1 },  .{ "ARG-NH2", 1 }, .{ "ASN-ND2", 1 }, .{ "GLN-NE2", 1 },
    .{ "HIS-NE2", 1 }, .{ "TRP-NE1", 1 },
});
const num_pi_elec_bonds_ligands = std.StaticStringMap(i64).initComptime(.{
    .{ "C.ar", 1 }, .{ "N.pl3", 0 }, .{ "C.2", 1 }, .{ "O.2", 1 }, .{ "O.co2", 1 },
    .{ "N.ar", 1 }, .{ "C.1", 2 },   .{ "N.1", 2 },
});
const num_pi_elec_conj_bonds_ligands = std.StaticStringMap(i64).initComptime(.{ .{ "N.am", 1 }, .{ "N.pl3", 1 } });

pub const BondMaker = struct {
    gpa: Allocator,
    disulfide_sq: f64 = DISULFIDE_DISTANCE * DISULFIDE_DISTANCE,
    fluoride_sq: f64 = FLUORIDE_DISTANCE * FLUORIDE_DISTANCE,
    h_dist_squared: f64 = HYDROGEN_DISTANCE * HYDROGEN_DISTANCE,
    default_dist_squared: f64 = DEFAULT_DISTANCE * DEFAULT_DISTANCE,
    max_sq_distance: f64 = 0,

    pub fn init(gpa: Allocator) BondMaker {
        var b: BondMaker = .{ .gpa = gpa };
        b.max_sq_distance = @max(@max(b.disulfide_sq, b.fluoride_sq), b.default_dist_squared);
        return b;
    }

    /// Apply table information on pi-electrons.
    pub fn addPiElectronTableInfo(self: *BondMaker, atoms: []const *Atom) !void {
        var buf: [64]u8 = undefined;
        _ = self;
        for (atoms) |atom| {
            if (atom.type == .hetatm) {
                if (num_pi_elec_bonds_ligands.get(atom.sybyl_type)) |v| atom.num_pi_elec_2_3_bonds = v;
                if (num_pi_elec_conj_bonds_ligands.get(atom.sybyl_type)) |v| atom.num_pi_elec_conj_2_3_bonds = v;
            }
            if (atom.type == .atom) {
                const key = std.fmt.bufPrint(&buf, "{s}-{s}", .{ atom.res_name, atom.name }) catch "";
                if (num_pi_elec_bonds_sidechains.get(key)) |v| atom.num_pi_elec_2_3_bonds = v;
                if (num_pi_elec_conj_bonds_sidechains.get(key)) |v| atom.num_pi_elec_conj_2_3_bonds = v;
                if (num_pi_elec_bonds_backbone.get(atom.name)) |v| atom.num_pi_elec_2_3_bonds = v;
                if (num_pi_elec_conj_bonds_backbone.get(atom.name)) |v| {
                    // last part to avoid including N-term
                    if (atom.bonded_atoms.items.len > 1) atom.num_pi_elec_conj_2_3_bonds = v;
                }
            }
        }
    }

    fn findBondsForAtoms(self: *BondMaker, atoms: []const *Atom) !void {
        const n = atoms.len;
        for (0..n) |i| {
            for (i + 1..n) |j| try self.findBondsPair(atoms[i], atoms[j]);
        }
    }

    fn findBondsForAtomsDisjoint(self: *BondMaker, atoms1: []const *Atom, atoms2: []const *Atom) !void {
        for (atoms1) |a1| {
            for (atoms2) |a2| try self.findBondsPair(a1, a2);
        }
    }

    fn findBondsPair(self: *BondMaker, atom1: *Atom, atom2: *Atom) !void {
        std.debug.assert(atom1 != atom2);
        for (atom2.bonded_atoms.items) |b| if (b == atom1) return;
        if (self.checkDistance(atom1, atom2)) {
            try makeBond(self.gpa, atom1, atom2);
            if (atom1.isElement("S") and atom2.isElement("S")) {
                atom1.cysteine_bridge = true;
                atom2.cysteine_bridge = true;
            }
        }
    }

    fn checkDistance(self: *const BondMaker, atom1: *const Atom, atom2: *const Atom) bool {
        const sq_dist = calc.squaredDistance(atom1, atom2);
        if (sq_dist > self.max_sq_distance) return false;
        // key = '{e1}-{e2}'; h_count = key.count('H')
        const h_count = std.mem.count(u8, atom1.element, "H") + std.mem.count(u8, atom2.element, "H");
        if (sq_dist < self.h_dist_squared and h_count == 1) return true;
        if (sq_dist < self.default_dist_squared and h_count == 0) return true;
        if (atom1.isElement("S") and atom2.isElement("S")) {
            if (sq_dist < self.disulfide_sq) return true;
        }
        if (atom1.isElement("F") and atom2.isElement("F")) {
            if (sq_dist < self.fluoride_sq) return true;
        }
        return false;
    }

    /// Finds all bonds for a list of atoms using spatial boxes.
    pub fn findBondsForAtomsUsingBoxes(self: *BondMaker, atoms: []const *Atom) !void {
        const gpa = self.gpa;
        const box_size = @max(BOX_SIZE, pm.pyPow(self.max_sq_distance, 0.5) + 0.01);
        const Key = [3]i64;
        var boxes: std.AutoArrayHashMapUnmanaged(Key, std.ArrayList(*Atom)) = .empty;
        for (atoms) |atom| {
            const key: Key = .{
                @intFromFloat(@floor(atom.x / box_size)),
                @intFromFloat(@floor(atom.y / box_size)),
                @intFromFloat(@floor(atom.z / box_size)),
            };
            const gop = try boxes.getOrPut(gpa, key);
            if (!gop.found_existing) gop.value_ptr.* = .empty;
            try gop.value_ptr.append(gpa, atom);
        }
        const offsets = [_][3]i64{
            .{ -1, -1, -1 }, .{ -1, -1, 0 }, .{ -1, -1, 1 },
            .{ -1, 0, -1 },  .{ -1, 0, 0 },  .{ -1, 0, 1 },
            .{ -1, 1, -1 },  .{ -1, 1, 0 },  .{ -1, 1, 1 },
            .{ 0, -1, -1 },  .{ 0, -1, 0 },  .{ 0, -1, 1 },
            .{ 0, 0, -1 },
        };
        const keys = boxes.keys();
        const values = boxes.values();
        for (keys, values) |k, value| {
            try self.findBondsForAtoms(value.items);
            for (offsets) |d| {
                const k2: Key = .{ k[0] + d[0], k[1] + d[1], k[2] + d[2] };
                const value2 = boxes.get(k2) orelse continue;
                try self.findBondsForAtomsDisjoint(value.items, value2.items);
            }
        }
    }
};

pub fn makeBond(gpa: Allocator, atom1: *Atom, atom2: *Atom) !void {
    if (atom1 == atom2) return;
    var in2 = false;
    for (atom2.bonded_atoms.items) |b| if (b == atom1) {
        in2 = true;
    };
    if (!in2) try atom2.bonded_atoms.append(gpa, atom1);
    var in1 = false;
    for (atom1.bonded_atoms.items) |b| if (b == atom2) {
        in1 = true;
    };
    if (!in1) try atom1.bonded_atoms.append(gpa, atom2);
}
