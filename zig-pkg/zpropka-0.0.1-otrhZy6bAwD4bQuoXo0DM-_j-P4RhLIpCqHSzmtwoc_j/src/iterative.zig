//! Ported from propka/iterative.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! Iterative pKa scheme for strongly interacting groups.

const std = @import("std");
const Allocator = std.mem.Allocator;
const group_mod = @import("group.zig");
const Group = group_mod.Group;
const Determinant = @import("determinant.zig").Determinant;
const Parameters = @import("parameters.zig").Parameters;
const energy = @import("energy.zig");

pub const UNK_MIN_VALUE: f64 = 0.005;

/// `[[group1, group2], [hbond, coulomb], [annihilation1, annihilation2]]`
pub const Interaction = struct {
    pair: [2]*Group,
    values: [2]f64,
    annihilation: [2]f64,
};

/// Temporary determinant: `[iterative_object, value]`.
const TempDet = struct { it: *Iterative, value: f64 };

const Iterative = struct {
    label: []const u8,
    group: *Group,
    res_name: []const u8,
    q: f64,
    pka_old: f64,
    pka_new: f64 = 0,
    pka_noniterative: f64,
    determinants: [3]std.ArrayList(TempDet) = .{ .empty, .empty, .empty },
    converged: bool = true,

    fn init(group: *Group) Iterative {
        var side_chain: f64 = 0.00;
        for (group.dets(.sidechain).items) |d| side_chain += d.value;
        var back_bone: f64 = 0.00;
        for (group.dets(.backbone).items) |d| back_bone += d.value;
        var coulomb: f64 = 0.00;
        for (group.dets(.coulomb).items) |d| coulomb += d.value;
        var p = group.model_pka;
        p += group.energy_volume;
        p += group.energy_local;
        p += side_chain;
        p += back_bone;
        p += coulomb;
        return .{
            .label = group.label,
            .group = group,
            .res_name = group.residue_type,
            .q = group.charge,
            .pka_noniterative = p,
            .pka_old = p,
        };
    }

    fn dets(self: *Iterative, t: group_mod.DetType) *std.ArrayList(TempDet) {
        return &self.determinants[@backingInt(t)];
    }
};

fn truthy(v: ?f64) bool {
    return if (v) |x| x != 0.0 else false;
}

/// Add iterative determinants to the list.
pub fn addToDeterminantList(gpa: Allocator, parameters: *const Parameters, group1: *Group, group2: *Group, dist: f64, list: *std.ArrayList(Interaction)) !void {
    const hbond_value = try energy.hydrogenBondInteraction(parameters, group1, group2);
    const coulomb_value = energy.electrostaticInteraction(parameters, group1, group2, dist);
    if (truthy(hbond_value) or truthy(coulomb_value)) {
        try list.append(gpa, .{
            .pair = .{ group1, group2 },
            .values = .{ hbond_value orelse 0.0, coulomb_value orelse 0.0 },
            .annihilation = .{ 0.0, 0.0 },
        });
    }
}

fn addIterativeAcidPair(gpa: Allocator, o1: *Iterative, o2: *Iterative, it: *Interaction) !void {
    const hbond_value = it.values[0];
    const coulomb_value = it.values[1];
    const diff = coulomb_value + 2 * hbond_value;
    const comp1 = o1.pka_old + it.annihilation[0] + diff;
    const comp2 = o2.pka_old + it.annihilation[1] + diff;
    it.annihilation[0] = 0.0;
    it.annihilation[1] = 0.0;
    if (comp1 > comp2) {
        try o1.dets(.sidechain).append(gpa, .{ .it = o2, .value = hbond_value });
        try o2.dets(.sidechain).append(gpa, .{ .it = o1, .value = -hbond_value });
        try o1.dets(.coulomb).append(gpa, .{ .it = o2, .value = coulomb_value });
        it.annihilation[0] = -diff;
    } else {
        try o2.dets(.sidechain).append(gpa, .{ .it = o1, .value = hbond_value });
        try o1.dets(.sidechain).append(gpa, .{ .it = o2, .value = -hbond_value });
        try o2.dets(.coulomb).append(gpa, .{ .it = o1, .value = coulomb_value });
        it.annihilation[1] = -diff;
    }
}

fn addIterativeBasePair(gpa: Allocator, o1: *Iterative, o2: *Iterative, it: *Interaction) !void {
    const hbond_value = it.values[0];
    const coulomb_value = it.values[1];
    var diff = coulomb_value + 2 * hbond_value;
    diff = -diff;
    const comp1 = o1.pka_old + it.annihilation[0] + diff;
    const comp2 = o2.pka_old + it.annihilation[1] + diff;
    it.annihilation[0] = 0.0;
    it.annihilation[1] = 0.0;
    if (comp1 < comp2) {
        try o1.dets(.sidechain).append(gpa, .{ .it = o2, .value = -hbond_value });
        try o2.dets(.sidechain).append(gpa, .{ .it = o1, .value = hbond_value });
        try o1.dets(.coulomb).append(gpa, .{ .it = o2, .value = -coulomb_value });
        it.annihilation[0] = -diff;
    } else {
        try o2.dets(.sidechain).append(gpa, .{ .it = o1, .value = -hbond_value });
        try o1.dets(.sidechain).append(gpa, .{ .it = o2, .value = hbond_value });
        try o2.dets(.coulomb).append(gpa, .{ .it = o1, .value = -coulomb_value });
        it.annihilation[1] = -diff;
    }
}

fn addIterativeIonPair(gpa: Allocator, parameters: *const Parameters, o1: *Iterative, o2: *Iterative, it: *Interaction) !void {
    const hbond_value = it.values[0];
    const coulomb_value = it.values[1];
    const q1 = o1.q;
    const q2 = o2.q;
    var comp1 = o1.pka_old + it.annihilation[0] + q1 * coulomb_value;
    var comp2 = o2.pka_old + it.annihilation[1] + q2 * coulomb_value;
    const excl = parameters.exclude_sidechain_interactions;
    if (!Parameters.inList(excl, o1.res_name)) comp1 += q1 * hbond_value;
    if (!Parameters.inList(excl, o2.res_name)) comp2 += q2 * hbond_value;
    var add_term = false;
    if (q1 == -1.0 and comp1 < comp2) {
        add_term = true;
    } else if (q1 == 1.0 and comp1 > comp2) {
        add_term = true;
    }
    it.annihilation[0] = 0.00;
    it.annihilation[1] = 0.00;
    if (add_term) {
        if (coulomb_value > UNK_MIN_VALUE) {
            try o1.dets(.coulomb).append(gpa, .{ .it = o2, .value = q1 * coulomb_value });
            it.annihilation[0] += -q1 * coulomb_value;
            try o2.dets(.coulomb).append(gpa, .{ .it = o1, .value = q2 * coulomb_value });
            it.annihilation[1] += -q2 * coulomb_value;
        }
        if (hbond_value > UNK_MIN_VALUE) {
            if (!Parameters.inList(excl, o1.res_name)) {
                try o1.dets(.sidechain).append(gpa, .{ .it = o2, .value = q1 * hbond_value });
                it.annihilation[0] += -q1 * hbond_value;
            }
            if (!Parameters.inList(excl, o2.res_name)) {
                try o2.dets(.sidechain).append(gpa, .{ .it = o1, .value = q2 * hbond_value });
                it.annihilation[1] += -q2 * hbond_value;
            }
        }
    }
}

/// Python `Iterative.__eq__`/`Group.__eq__` between an iterative and a group.
fn iterEqGroup(it: *const Iterative, g: *const Group) bool {
    if (it.group.atom.type == .atom) return std.mem.eql(u8, it.label, g.label);
    return std.mem.eql(u8, it.label, g.label) and it.group.atom.res_num == g.atom.res_num;
}

/// Add determinants iteratively.
pub fn addDeterminants(gpa: Allocator, parameters: *const Parameters, interactions: []Interaction) !void {
    var iteratives: std.ArrayList(*Iterative) = .empty;
    var done_group: std.ArrayList(*Group) = .empty;
    for (interactions) |inter| {
        for (inter.pair) |group| {
            if (Group.containsEq(done_group.items, group)) continue;
            const ni = try gpa.create(Iterative);
            ni.* = Iterative.init(group);
            try iteratives.append(gpa, ni);
            try done_group.append(gpa, group);
        }
    }
    // pair -> iterative objects (find_iterative), resolved once
    const pair_its = try gpa.alloc([2]*Iterative, interactions.len);
    for (interactions, 0..) |inter, k| {
        var it0: ?*Iterative = null;
        var it1: ?*Iterative = null;
        for (iteratives.items) |itv| {
            if (iterEqGroup(itv, inter.pair[0])) {
                it0 = itv;
            } else if (iterEqGroup(itv, inter.pair[1])) {
                it1 = itv;
            }
        }
        pair_its[k] = .{ it0 orelse return error.IterativeNotFound, it1 orelse return error.IterativeNotFound };
    }
    var converged = false;
    var iteration: usize = 0;
    while (!converged) {
        iteration += 1;
        for (iteratives.items) |itres| {
            for (&itres.determinants) |*l| l.clearRetainingCapacity();
            itres.pka_new = itres.pka_noniterative;
        }
        for (interactions, 0..) |*inter, k| {
            const o1 = pair_its[k][0];
            const o2 = pair_its[k][1];
            if (o1.q < 0.0 and o2.q < 0.0) {
                try addIterativeAcidPair(gpa, o1, o2, inter);
            } else if (o1.q > 0.0 and o2.q > 0.0) {
                try addIterativeBasePair(gpa, o1, o2, inter);
            } else {
                try addIterativeIonPair(gpa, parameters, o1, o2, inter);
            }
        }
        for (iteratives.items) |itres| {
            for (group_mod.det_types) |t| {
                for (itres.dets(t).items) |d| itres.pka_new += d.value;
            }
        }
        converged = true;
        for (iteratives.items) |itres| {
            if (itres.pka_new == itres.pka_old) {
                itres.converged = true;
            } else {
                itres.converged = false;
                converged = false;
            }
        }
        for (iteratives.items) |itres| itres.pka_old = itres.pka_new;
        if (iteration == 10) break;
    }
    // creating real determinants and adding them to group object
    for (iteratives.items) |itres| {
        for (group_mod.det_types) |t| {
            for (itres.dets(t).items) |d| {
                if (d.value > UNK_MIN_VALUE or d.value < -UNK_MIN_VALUE) {
                    try itres.group.dets(t).append(gpa, Determinant.init(d.it.group, d.value));
                }
            }
        }
    }
}
