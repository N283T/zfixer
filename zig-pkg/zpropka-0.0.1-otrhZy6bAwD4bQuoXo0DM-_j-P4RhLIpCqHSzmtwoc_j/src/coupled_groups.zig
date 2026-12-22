//! Ported from propka/coupled_groups.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! Detection of non-covalently (energetically) coupled groups. Only the
//! parts that influence results are ported; the verbose `-d` report
//! (`print_out_swaps`) is not.

const std = @import("std");
const pm = @import("pymath.zig");
const group_mod = @import("group.zig");
const Group = group_mod.Group;
const Determinant = @import("determinant.zig").Determinant;
const Parameters = @import("parameters.zig").Parameters;
const ConformationContainer = @import("conformation_container.zig").ConformationContainer;

const CouplingData = struct {
    coupling_factor: f64,
};

fn pyMax(a: f64, b: f64) f64 {
    return if (b > a) b else a;
}
fn pyMin(a: f64, b: f64) f64 {
    return if (b < a) b else a;
}

fn isCoupledProtonationStateProbability(conf: *ConformationContainer, group1: *Group, group2: *Group, return_on_fail: bool) !CouplingData {
    const params = conf.parameters;
    const interaction_energy = pyMax(getInteraction(group1, group2), getInteraction(group2, group1));
    if (interaction_energy <= params.min_interaction_energy and return_on_fail) return .{ .coupling_factor = -1.0 };
    for ([_]*Group{ group1, group2 }) |g| {
        if (g.intrinsic_pka == null) g.calculateIntrinsicPka();
    }
    // pH 'variable' -> use the lower of the two pKa values
    var use_ph: f64 = undefined;
    if (std.mem.eql(u8, params.pH, "variable")) {
        use_ph = pyMin(group1.pka_value, group2.pka_value);
    } else {
        use_ph = try pm.parseFloat(params.pH);
    }
    const default_energy = conf.calculateFoldingEnergy(use_ph, params.reference);
    const default_pka1 = group1.pka_value;
    const default_pka2 = group2.pka_value;
    if (pyMax(default_pka1, default_pka2) < params.min_pka or pyMin(default_pka1, default_pka2) > params.max_pka) {
        if (return_on_fail) return .{ .coupling_factor = -1.0 };
    }
    // Swap interactions and re-calculate pKa values
    try swapInteractions(conf, group1, group2);
    group1.calculateTotalPka();
    group2.calculateTotalPka();
    const swapped_energy = conf.calculateFoldingEnergy(use_ph, params.reference);
    const swapped_pka1 = group1.pka_value;
    const swapped_pka2 = group2.pka_value;
    const pka_shift1 = swapped_pka1 - default_pka1;
    const pka_shift2 = swapped_pka2 - default_pka2;
    // Swap back to original protonation state
    try swapInteractions(conf, group1, group2);
    group1.calculateTotalPka();
    group2.calculateTotalPka();
    if (@abs(default_energy - swapped_energy) > params.max_free_energy_diff and return_on_fail) return .{ .coupling_factor = -1.0 };
    if (pyMax(@abs(pka_shift1), @abs(pka_shift2)) < params.min_swap_pka_shift and return_on_fail) return .{ .coupling_factor = -1.0 };
    if (@abs(group1.intrinsic_pka.? - group2.intrinsic_pka.?) > params.max_intrinsic_pka_diff and return_on_fail) return .{ .coupling_factor = -1.0 };
    const factor = getFreeEnergyDiffFactor(params, default_energy, swapped_energy) *
        getPkaDiffFactor(params, group1.intrinsic_pka.?, group2.intrinsic_pka.?) *
        getInteractionFactor(params, interaction_energy);
    return .{ .coupling_factor = factor };
}

fn getPkaDiffFactor(params: *const Parameters, pka1: f64, pka2: f64) f64 {
    const diff = @abs(pka1 - pka2);
    var res: f64 = 0.0;
    if (diff <= params.max_intrinsic_pka_diff) res = 1 - pm.pyPow(diff / params.max_intrinsic_pka_diff, 2);
    return res;
}

fn getFreeEnergyDiffFactor(params: *const Parameters, e1: f64, e2: f64) f64 {
    const diff = @abs(e1 - e2);
    var res: f64 = 0.0;
    if (diff <= params.max_free_energy_diff) res = 1 - pm.pyPow(diff / params.max_free_energy_diff, 2);
    return res;
}

fn getInteractionFactor(params: *const Parameters, interaction_energy_in: f64) f64 {
    var res: f64 = 0.0;
    const ie = @abs(interaction_energy_in);
    if (ie >= params.min_interaction_energy) {
        res = (ie - params.min_interaction_energy) / (1.0 + ie - params.min_interaction_energy);
    }
    return res;
}

/// Find coupled residues in a conformation.
pub fn identifyNonCovalentlyCoupledGroups(conf: *ConformationContainer) !void {
    const titratable = try conf.getTitratableGroups();
    if (!conf.non_covalently_coupled_groups) {
        for (titratable) |group1| {
            for (titratable) |group2| {
                if (group1.eq(group2)) break;
                if (!Group.containsEq(group2.non_covalently_coupled_groups.items, group1)) {
                    const data = try isCoupledProtonationStateProbability(conf, group1, group2, true);
                    if (data.coupling_factor > 0.0) try group1.coupleNonCovalently(conf.molecular_container.gpa(), group2);
                }
            }
        }
    }
}

/// Interaction energy between two groups (side chain + Coulomb).
fn getInteraction(group1: *Group, group2: *Group) f64 {
    var e: f64 = 0.0;
    for ([_]group_mod.DetType{ .sidechain, .coulomb }) |t| {
        for (group1.dets(t).items) |d| {
            if (group2.eq(d.group)) e += d.value;
        }
    }
    return e;
}

fn swapInteractions(conf: *ConformationContainer, group1: *Group, group2: *Group) !void {
    const gpa = conf.molecular_container.gpa();
    try transferDeterminant(gpa, group1.dets(.coulomb), group2.dets(.coulomb), group1.label, group2.label);
    try transferDeterminant(gpa, group1.dets(.sidechain), group2.dets(.sidechain), group1.label, group2.label);
    group1.calculateTotalPka();
    group2.calculateTotalPka();
}

fn transferDeterminant(gpa: std.mem.Allocator, d1: *std.ArrayList(Determinant), d2: *std.ArrayList(Determinant), label1: []const u8, label2: []const u8) !void {
    var from1to2: std.ArrayList(Determinant) = .empty;
    var from2to1: std.ArrayList(Determinant) = .empty;
    var keep1: std.ArrayList(Determinant) = .empty;
    var keep2: std.ArrayList(Determinant) = .empty;
    for (d1.items) |d| {
        if (std.mem.eql(u8, d.label, label2)) try from1to2.append(gpa, d) else try keep1.append(gpa, d);
    }
    for (d2.items) |d| {
        if (std.mem.eql(u8, d.label, label1)) try from2to1.append(gpa, d) else try keep2.append(gpa, d);
    }
    // determinants2 = original minus from2to1, plus from1to2 (relabelled)
    // determinants1 = original minus from1to2, plus from2to1 (relabelled)
    for (from1to2.items) |*d| d.label = label1;
    for (from2to1.items) |*d| d.label = label2;
    d1.clearRetainingCapacity();
    try d1.appendSlice(gpa, keep1.items);
    try d1.appendSlice(gpa, from2to1.items);
    d2.clearRetainingCapacity();
    try d2.appendSlice(gpa, keep2.items);
    try d2.appendSlice(gpa, from1to2.items);
}
