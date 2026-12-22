//! Ported from propka/energy.py and propka/version.py (VersionA)
//! (PROPKA 3.5.1, LGPL-2.1).
//!
//! Energy calculations. PROPKA dispatches these through a `Version` object;
//! only `VersionA` (the version selected by the default `propka.cfg`) is
//! ported, so the dispatch is resolved statically here.

const std = @import("std");
const pm = @import("pymath.zig");
const Atom = @import("atom.zig").Atom;
const Group = @import("group.zig").Group;
const Parameters = @import("parameters.zig").Parameters;
const ConformationContainer = @import("conformation_container.zig").ConformationContainer;
const calc = @import("calculations.zig");

pub const UNK_MIN_DISTANCE: f64 = 2.75;
pub const UNK_DIELECTRIC1: f64 = 160;
pub const UNK_DIELECTRIC2: f64 = 30;
pub const UNK_PKA_SCALING1: f64 = 244.12;
pub const UNK_BACKBONE_DISTANCE1: f64 = 6.0;
pub const UNK_BACKBONE_DISTANCE2: f64 = 3.0;
pub const UNK_FANGLE_MIN: f64 = 0.001;
pub const UNK_PKA_SCALING2: f64 = 0.8;
pub const COMBINED_NUM_BURIED_MAX: f64 = 900;
pub const SEPARATE_NUM_BURIED_MAX: f64 = 400;

fn minDistance4th() f64 {
    return pm.pyPow(UNK_MIN_DISTANCE, 4);
}

/// Calculate desolvation terms for group.
pub fn radialVolumeDesolvation(conf: *ConformationContainer, parameters: *const Parameters, group: *Group) !void {
    const all_atoms = try group.atom.conformation_container.?.getNonHydrogenAtoms();
    _ = conf;
    var volume: f64 = 0.0;
    group.num_volume = 0;
    const min_dist_4th = minDistance4th();
    const desolv_sq = parameters.desolvCutoffSquared();
    const buried_sq = parameters.buriedCutoffSquared();
    for (all_atoms) |atom| {
        // ignore atoms in the same residue
        if (atom.res_num == group.atom.res_num and std.mem.eql(u8, atom.chain_id, group.atom.chain_id)) continue;
        const sq_dist = calc.squaredDistance(group, atom);
        if (sq_dist < desolv_sq) {
            var dvol: f64 = undefined;
            if (atom.isElement("C") and !atom.isName("CA") and !atom.isName("C")) {
                dvol = parameters.VanDerWaalsVolume.get("C4").?;
            } else {
                dvol = parameters.VanDerWaalsVolume.get(atom.element) orelse 1.0;
            }
            const dv_inc = dvol / @max(min_dist_4th, sq_dist * sq_dist);
            volume += dv_inc;
        }
        if (sq_dist < buried_sq) group.num_volume += 1;
    }
    group.buried = calculateWeight(parameters, group.num_volume);
    const scale_factor = calculateScaleFactor(parameters, group.buried);
    const volume_after_allowance = pyMax(0.00, volume - parameters.desolvationAllowance);
    group.energy_volume = group.charge * parameters.desolvationPrefactor * volume_after_allowance * scale_factor;
}

/// Python `max(a, b)` (returns `a` unless `b > a`).
fn pyMax(a: f64, b: f64) f64 {
    return if (b > a) b else a;
}
/// Python `min(a, b)` (returns `a` unless `b < a`).
fn pyMin(a: f64, b: f64) f64 {
    return if (b < a) b else a;
}

pub fn calculateScaleFactor(parameters: *const Parameters, weight: f64) f64 {
    return 1.0 - (1.0 - parameters.desolvationSurfaceScalingFactor) * (1.0 - weight);
}

pub fn calculateWeight(parameters: *const Parameters, num_volume: f64) f64 {
    var weight = (num_volume - parameters.Nmin) / (parameters.Nmax - parameters.Nmin);
    weight = pyMin(1.0, weight);
    weight = pyMax(0.0, weight);
    return weight;
}

pub fn calculatePairWeight(parameters: *const Parameters, num_volume1: f64, num_volume2: f64) f64 {
    const num_volume = num_volume1 + num_volume2;
    const num_min = 2 * parameters.Nmin;
    const num_max = 2 * parameters.Nmax;
    var weight = (num_volume - num_min) / (num_max - num_min);
    weight = pyMin(1.0, weight);
    weight = pyMax(0.0, weight);
    return weight;
}

/// Hydrogen-bond interaction pKa shift.
pub fn hydrogenBondEnergy(dist: f64, dpka_max: f64, cutoffs: [2]f64, f_angle: f64) f64 {
    var value: f64 = undefined;
    if (dist < cutoffs[0]) {
        value = 1.00;
    } else if (dist > cutoffs[1]) {
        value = 0.00;
    } else {
        value = 1.0 - (dist - cutoffs[0]) / (cutoffs[1] - cutoffs[0]);
    }
    const dpka = dpka_max * value * f_angle;
    return @abs(dpka);
}

pub const AngleDistance = struct { dist_12: f64, f_angle: f64, dist_23: f64 };

/// Distance and angle factors for three atoms (atom1 may be replaced by a
/// center point).
pub fn angleDistanceFactors(atom1: ?*const Atom, atom2: *const Atom, atom3: *const Atom, center: ?[3]f64) AngleDistance {
    var dx_32 = atom2.x - atom3.x;
    var dy_32 = atom2.y - atom3.y;
    var dz_32 = atom2.z - atom3.z;
    const dist_23 = pm.pySqrt(dx_32 * dx_32 + dy_32 * dy_32 + dz_32 * dz_32);
    dx_32 = dx_32 / dist_23;
    dy_32 = dy_32 / dist_23;
    dz_32 = dz_32 / dist_23;
    var dx_21: f64 = undefined;
    var dy_21: f64 = undefined;
    var dz_21: f64 = undefined;
    if (atom1) |a1| {
        dx_21 = a1.x - atom2.x;
        dy_21 = a1.y - atom2.y;
        dz_21 = a1.z - atom2.z;
    } else {
        const c = center.?;
        dx_21 = c[0] - atom2.x;
        dy_21 = c[1] - atom2.y;
        dz_21 = c[2] - atom2.z;
    }
    const dist_12 = pm.pySqrt(dx_21 * dx_21 + dy_21 * dy_21 + dz_21 * dz_21);
    dx_21 = dx_21 / dist_12;
    dy_21 = dy_21 / dist_12;
    dz_21 = dz_21 / dist_12;
    const f_angle = dx_21 * dx_32 + dy_21 * dy_32 + dz_21 * dz_32;
    return .{ .dist_12 = dist_12, .f_angle = f_angle, .dist_23 = dist_23 };
}

pub const HBParams = struct { dpka_max: f64, cutoff: [2]f64 };

/// VersionA.get_hydrogen_bond_parameters
pub fn getHydrogenBondParameters(parameters: *const Parameters, atom1: *const Atom, atom2: *const Atom) HBParams {
    return .{
        .dpka_max = parameters.sidechain_interaction,
        .cutoff = parameters.sidechain_cutoffs.getValue(atom1.group_type, atom2.group_type),
    };
}

pub const BBParams = struct { v: f64, c: [2]f64 };

/// VersionA.get_backbone_hydrogen_bond_parameters
pub fn getBackboneHydrogenBondParameters(parameters: *const Parameters, backbone_atom: *const Atom, atom: *const Atom) ?BBParams {
    const bt = backbone_atom.group_type orelse return null;
    const at = atom.group_type orelse return null;
    if (std.mem.eql(u8, bt, "BBC")) {
        if (parameters.backbone_CO_hydrogen_bond.get(at)) |l| {
            return .{ .v = l.items[0], .c = .{ l.items[1], l.items[2] } };
        }
    }
    if (std.mem.eql(u8, bt, "BBN")) {
        if (parameters.backbone_NH_hydrogen_bond.get(at)) |l| {
            return .{ .v = l.items[0], .c = .{ l.items[1], l.items[2] } };
        }
    }
    return null;
}

/// Hydrogen bond interaction energy between two groups (null = None).
pub fn hydrogenBondInteraction(parameters: *const Parameters, group1: *Group, group2: *Group) !?f64 {
    const atoms1 = group1.getInteractionAtoms(group2);
    const atoms2 = group2.getInteractionAtoms(group1);
    const sd = calc.getSmallestDistance(*Atom, atoms1, atoms2);
    const closest1 = sd.atom1 orelse return null;
    const closest2 = sd.atom2 orelse return null;
    var dist = sd.dist;
    const hb = getHydrogenBondParameters(parameters, closest1, closest2);
    const dpka_max = hb.dpka_max;
    const cutoff = hb.cutoff;
    if (dist >= cutoff[1]) return null;
    const min_hbond_dist: i64 = @intFromFloat(parameters.min_bond_distance_for_hydrogen_bonds);
    if (group1.atom.isAtomWithinBondDistance(group2.atom, min_hbond_dist, 1)) return null;
    var f_angle: f64 = 1.0;
    const angular = parameters.angular_dependent_sidechain_interactions;
    if (Parameters.inList(angular, group2.type)) {
        if (closest2.isElement("H")) {
            const heavy = closest2.bonded_atoms.items[0];
            const r = angleDistanceFactors(closest1, closest2, heavy, null);
            dist = r.dist_12;
            f_angle = r.f_angle;
        } else {
            f_angle = 0.0;
        }
    } else if (Parameters.inList(angular, group1.type)) {
        if (closest1.isElement("H")) {
            const heavy = closest1.bonded_atoms.items[0];
            const r = angleDistanceFactors(closest2, closest1, heavy, null);
            dist = r.dist_12;
            f_angle = r.f_angle;
        } else {
            f_angle = 0.0;
        }
    }
    _ = calculatePairWeight(parameters, group1.num_volume, group2.num_volume);
    const exc = try checkExceptions(parameters, group1, group2);
    if (exc.exception) return exc.value;
    return hydrogenBondEnergy(dist, dpka_max, cutoff, f_angle);
}

/// Electrostatic interaction between two groups (null = None).
pub fn electrostaticInteraction(parameters: *const Parameters, group1: *Group, group2: *Group, dist: f64) ?f64 {
    if (!checkCoulombPair(parameters, group1, group2, dist)) return null;
    const weight = calculatePairWeight(parameters, group1.num_volume, group2.num_volume);
    return coulombEnergy(dist, weight, parameters);
}

pub fn checkCoulombPair(parameters: *const Parameters, group1: *const Group, group2: *const Group, dist: f64) bool {
    const num_volume = group1.num_volume + group2.num_volume;
    var do_coulomb = true;
    if (!(group1.titratable and group2.titratable)) do_coulomb = false;
    if (dist > parameters.coulomb_cutoff2) do_coulomb = false;
    if (num_volume < parameters.Nmin) do_coulomb = false;
    return do_coulomb;
}

/// Coulomb interaction pKa shift.
pub fn coulombEnergy(dist_in: f64, weight: f64, parameters: *const Parameters) f64 {
    const diel = UNK_DIELECTRIC1 - (UNK_DIELECTRIC1 - UNK_DIELECTRIC2) * weight;
    const dist = pyMax(dist_in, parameters.coulomb_cutoff1);
    var scale = (dist - parameters.coulomb_cutoff2) / (parameters.coulomb_cutoff1 - parameters.coulomb_cutoff2);
    scale = pyMax(0.0, scale);
    scale = pyMin(1.0, scale);
    const dpka = UNK_PKA_SCALING1 / (diel * dist) * scale;
    return @abs(dpka);
}

/// Backbone reorganization term.
pub fn backboneReorganization(conformation: *ConformationContainer) !void {
    const titratable_groups = try conformation.getBackboneReorganisationGroups();
    const bbc_groups = try conformation.getBackboneCoGroups();
    for (titratable_groups) |tg| {
        const weight = tg.buried;
        var dpka: f64 = 0.00;
        for (bbc_groups) |bbc| {
            const center = [3]f64{ tg.x, tg.y, tg.z };
            const atom2 = bbc.getInteractionAtoms(tg)[0];
            const r = angleDistanceFactors(null, atom2, bbc.atom, center);
            if (r.dist_12 < UNK_BACKBONE_DISTANCE1 and r.f_angle > UNK_FANGLE_MIN) {
                const value = 1.0 - (r.dist_12 - UNK_BACKBONE_DISTANCE2) / (UNK_BACKBONE_DISTANCE1 - UNK_BACKBONE_DISTANCE2);
                dpka += UNK_PKA_SCALING2 * pyMin(1.0, value);
            }
        }
        tg.energy_local = dpka * weight;
    }
}

pub const Exception = struct { exception: bool, value: f64 };

/// Checks for atypical behavior in interactions between two groups.
pub fn checkExceptions(parameters: *const Parameters, group1: *Group, group2: *Group) !Exception {
    const t1 = group1.type;
    const t2 = group2.type;
    const eq = std.mem.eql;
    if (eq(u8, t1, "COO") and eq(u8, t2, "ARG")) return checkCooArgException(parameters, group1, group2);
    if (eq(u8, t1, "ARG") and eq(u8, t2, "COO")) return checkCooArgException(parameters, group2, group1);
    if (eq(u8, t1, "COO") and eq(u8, t2, "COO")) return checkCooCooException(parameters, group1, group2);
    if (eq(u8, t1, "CYS") and eq(u8, t2, "CYS")) return .{ .exception = checkBuried(group1.num_volume, group2.num_volume), .value = parameters.CYS_CYS_exception };
    if ((eq(u8, t1, "COO") and eq(u8, t2, "HIS")) or (eq(u8, t1, "HIS") and eq(u8, t2, "COO")))
        return .{ .exception = checkBuried(group1.num_volume, group2.num_volume), .value = parameters.COO_HIS_exception };
    if ((eq(u8, t1, "OCO") and eq(u8, t2, "HIS")) or (eq(u8, t1, "HIS") and eq(u8, t2, "OCO")))
        return .{ .exception = checkBuried(group1.num_volume, group2.num_volume), .value = parameters.OCO_HIS_exception };
    if ((eq(u8, t1, "CYS") and eq(u8, t2, "HIS")) or (eq(u8, t1, "HIS") and eq(u8, t2, "CYS")))
        return .{ .exception = checkBuried(group1.num_volume, group2.num_volume), .value = parameters.CYS_HIS_exception };
    return .{ .exception = false, .value = 0 };
}

fn checkCooArgException(parameters: *const Parameters, group_coo: *Group, group_arg: *Group) !Exception {
    var value_tot: f64 = 0.00;
    var buf_coo: [64]*Atom = undefined;
    var buf_arg: [64]*Atom = undefined;
    const ic = group_coo.getInteractionAtoms(group_arg);
    const ia = group_arg.getInteractionAtoms(group_coo);
    var n_coo: usize = @min(ic.len, buf_coo.len);
    var n_arg: usize = @min(ia.len, buf_arg.len);
    @memcpy(buf_coo[0..n_coo], ic[0..n_coo]);
    @memcpy(buf_arg[0..n_arg], ia[0..n_arg]);
    for (0..2) |_| {
        const sd = calc.getSmallestDistance(*Atom, buf_coo[0..n_coo], buf_arg[0..n_arg]);
        const coo_atom = sd.atom1 orelse continue;
        const arg_atom = sd.atom2 orelse continue;
        var dist = sd.dist;
        const hb = getHydrogenBondParameters(parameters, coo_atom, arg_atom);
        var f_angle: f64 = 1.00;
        if (Parameters.inList(parameters.angular_dependent_sidechain_interactions, group_arg.type)) {
            const atom3 = arg_atom.bonded_atoms.items[0];
            const r = angleDistanceFactors(coo_atom, arg_atom, atom3, null);
            dist = r.dist_12;
            f_angle = r.f_angle;
        }
        value_tot += hydrogenBondEnergy(dist, hb.dpka_max, hb.cutoff, f_angle);
        removeAtom(&buf_coo, &n_coo, coo_atom);
        removeAtom(&buf_arg, &n_arg, arg_atom);
    }
    return .{ .exception = true, .value = value_tot };
}

fn removeAtom(buf: *[64]*Atom, n: *usize, a: *Atom) void {
    for (buf[0..n.*], 0..) |x, i| {
        if (x == a) {
            var j = i;
            while (j + 1 < n.*) : (j += 1) buf[j] = buf[j + 1];
            n.* -= 1;
            return;
        }
    }
}

fn checkCooCooException(parameters: *const Parameters, group1: *Group, group2: *Group) !Exception {
    const a12 = group1.getInteractionAtoms(group2);
    const a21 = group2.getInteractionAtoms(group1);
    const sd = calc.getSmallestDistance(*Atom, a12, a21);
    const c1 = sd.atom1 orelse return error.MissingInteractionAtoms;
    const c2 = sd.atom2 orelse return error.MissingInteractionAtoms;
    const hb = getHydrogenBondParameters(parameters, c1, c2);
    const f_angle: f64 = 1.00;
    var value = hydrogenBondEnergy(sd.dist, hb.dpka_max, hb.cutoff, f_angle);
    const weight = calculatePairWeight(parameters, group1.num_volume, group2.num_volume);
    value = value * (1.0 + weight);
    return .{ .exception = true, .value = value };
}

pub fn checkBuried(num_volume1: f64, num_volume2: f64) bool {
    if ((num_volume1 + num_volume2 <= COMBINED_NUM_BURIED_MAX) and
        (num_volume1 <= SEPARATE_NUM_BURIED_MAX or num_volume2 <= SEPARATE_NUM_BURIED_MAX))
        return false;
    return true;
}
