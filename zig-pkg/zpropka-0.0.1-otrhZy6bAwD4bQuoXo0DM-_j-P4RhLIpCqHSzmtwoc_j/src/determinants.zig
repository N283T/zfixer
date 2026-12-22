//! Ported from propka/determinants.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! Functions to set up determinants (pKa perturbations) between groups.

const std = @import("std");
const pm = @import("pymath.zig");
const Allocator = std.mem.Allocator;
const Atom = @import("atom.zig").Atom;
const Group = @import("group.zig").Group;
const Determinant = @import("determinant.zig").Determinant;
const Parameters = @import("parameters.zig").Parameters;
const ConformationContainer = @import("conformation_container.zig").ConformationContainer;
const energy = @import("energy.zig");
const iterative = @import("iterative.zig");
const calc = @import("calculations.zig");

pub const FANGLE_MIN: f64 = 0.001;

/// Python truthiness of an optional float (None and 0.0 are false).
fn truthy(v: ?f64) bool {
    return if (v) |x| x != 0.0 else false;
}

/// Add side-chain and coulomb determinants to all residues.
pub fn setDeterminants(gpa: Allocator, parameters: *const Parameters, groups: []*Group) !void {
    var interactions: std.ArrayList(iterative.Interaction) = .empty;
    for (groups) |group1| {
        for (groups) |group2| {
            if (group1.eq(group2)) break;
            // do not calculate interactions for coupled groups
            if (Group.containsEq(group1.covalently_coupled_groups.items, group2)) break;
            const dist = calc.distance(group1, group2);
            if (dist < parameters.coulomb_cutoff2) {
                const itype = parameters.interaction_matrix.getValue(group1.type, group2.type) orelse continue;
                if (std.mem.eql(u8, itype, "I")) {
                    try iterative.addToDeterminantList(gpa, parameters, group1, group2, dist, &interactions);
                } else if (std.mem.eql(u8, itype, "N")) {
                    try addDeterminants(gpa, parameters, group1, group2, dist);
                }
            }
        }
    }
    try iterative.addDeterminants(gpa, parameters, interactions.items);
}

fn addDeterminants(gpa: Allocator, parameters: *const Parameters, group1: *Group, group2: *Group, dist: f64) !void {
    try addSidechainDeterminants(gpa, parameters, group1, group2);
    try addCoulombDeterminants(gpa, parameters, group1, group2, dist);
}

fn addSidechainDeterminants(gpa: Allocator, parameters: *const Parameters, group1: *Group, group2: *Group) !void {
    const hb = try energy.hydrogenBondInteraction(parameters, group1, group2);
    if (!truthy(hb)) return;
    const v = hb.?;
    var d1: Determinant = undefined;
    var d2: Determinant = undefined;
    if (group1.charge == group2.charge) {
        if (group1.model_pka < group2.model_pka) {
            d1 = Determinant.init(group2, -v);
            d2 = Determinant.init(group1, v);
        } else {
            d1 = Determinant.init(group2, v);
            d2 = Determinant.init(group1, -v);
        }
    } else {
        d1 = Determinant.init(group2, v * group1.charge);
        d2 = Determinant.init(group1, v * group2.charge);
    }
    try group1.dets(.sidechain).append(gpa, d1);
    try group2.dets(.sidechain).append(gpa, d2);
}

fn addCoulombDeterminants(gpa: Allocator, parameters: *const Parameters, group1: *Group, group2: *Group, dist: f64) !void {
    const ci = energy.electrostaticInteraction(parameters, group1, group2, dist);
    if (!truthy(ci)) return;
    const value = ci.?;
    const q1 = group1.charge;
    const q2 = group2.charge;
    if (q1 < 0.0 and q2 < 0.0) {
        // both are acids: the higher pKa is raised
        if (group1.model_pka > group2.model_pka) {
            try group1.dets(.coulomb).append(gpa, Determinant.init(group2, value));
        } else {
            try group2.dets(.coulomb).append(gpa, Determinant.init(group1, value));
        }
    } else if (q1 > 0.0 and q2 > 0.0) {
        // both are bases: the lower pKa is lowered
        if (group1.model_pka < group2.model_pka) {
            try group1.dets(.coulomb).append(gpa, Determinant.init(group2, -value));
        } else {
            try group2.dets(.coulomb).append(gpa, Determinant.init(group1, -value));
        }
    } else {
        // one of each
        try group1.dets(.coulomb).append(gpa, Determinant.init(group2, q1 * value));
        try group2.dets(.coulomb).append(gpa, Determinant.init(group1, q2 * value));
    }
}

/// Add ion determinants and perturbations.
pub fn setIonDeterminants(conf: *ConformationContainer, parameters: *const Parameters) !void {
    const gpa = conf.molecular_container.gpa();
    const ions = try conf.getIons();
    const cut2 = parameters.coulombCutoff2Squared();
    for (try conf.getTitratableGroups()) |tg| {
        for (ions) |ion| {
            const dist_sq = calc.squaredDistance(tg, ion);
            if (dist_sq < cut2) {
                const weight = energy.calculatePairWeight(parameters, tg.num_volume, ion.num_volume);
                const value = -ion.charge * energy.coulombEnergy(pm.pySqrt(dist_sq), weight, parameters);
                try tg.dets(.coulomb).append(gpa, Determinant.init(ion, value));
            }
        }
    }
}

/// Set determinants between titratable and backbone groups.
pub fn setBackboneDeterminants(gpa: Allocator, parameters: *const Parameters, titratable_groups: []*Group, backbone_groups: []*Group) !void {
    for (titratable_groups) |tg| {
        const tg_atoms = tg.interaction_atoms_for_acids;
        if (tg_atoms.len == 0) continue;
        for (backbone_groups) |bb| {
            const bb_atoms = bb.getInteractionAtoms(tg);
            if (bb_atoms.len == 0) continue;
            const sd = calc.getSmallestDistance(*Atom, bb_atoms, tg_atoms);
            const backbone_atom = sd.atom1.?;
            const titratable_atom = sd.atom2.?;
            const dist = sd.dist;
            const p = energy.getBackboneHydrogenBondParameters(parameters, backbone_atom, titratable_atom) orelse continue;
            const dpka_max = p.v;
            const cutoff1 = p.c[0];
            const cutoff2 = p.c[1];
            if (dist < cutoff2) {
                var f_angle: f64 = 1.0;
                if (std.mem.eql(u8, bb.type, "BBC")) {
                    if (Parameters.inList(parameters.angular_dependent_sidechain_interactions, tg.type)) {
                        if (titratable_atom.isElement("H")) {
                            const heavy = titratable_atom.bonded_atoms.items[0];
                            f_angle = energy.angleDistanceFactors(heavy, titratable_atom, backbone_atom, null).f_angle;
                        } else {
                            f_angle = 0.0;
                        }
                    }
                }
                if (std.mem.eql(u8, bb.type, "BBN")) {
                    if (backbone_atom.isElement("H")) {
                        const backbone_n = backbone_atom.bonded_atoms.items[0];
                        f_angle = energy.angleDistanceFactors(titratable_atom, backbone_atom, backbone_n, null).f_angle;
                    } else {
                        f_angle = 0.0;
                    }
                }
                if (f_angle > FANGLE_MIN) {
                    const value = tg.charge * energy.hydrogenBondEnergy(dist, dpka_max, .{ cutoff1, cutoff2 }, f_angle);
                    try tg.dets(.backbone).append(gpa, Determinant.init(bb, value));
                }
            }
        }
    }
}
