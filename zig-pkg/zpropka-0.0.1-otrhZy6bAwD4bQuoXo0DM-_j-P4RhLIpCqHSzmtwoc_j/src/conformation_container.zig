//! Ported from propka/conformation_container.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! Container data structure for molecular conformations.

const std = @import("std");
const Allocator = std.mem.Allocator;
const Atom = @import("atom.zig").Atom;
const group_mod = @import("group.zig");
const Group = group_mod.Group;
const Determinant = @import("determinant.zig").Determinant;
const Parameters = @import("parameters.zig").Parameters;
const MolecularContainer = @import("molecular_container.zig").MolecularContainer;
const ligand = @import("ligand.zig");
const energy = @import("energy.zig");
const determinants = @import("determinants.zig");
const coupled_groups = @import("coupled_groups.zig");
const calc = @import("calculations.zig");

pub const UNICODE_MULTIPLIER: f64 = 1e7;
pub const RESIDUE_MULTIPLIER: f64 = 1000;

pub const GroupList = std.ArrayList(*Group);

pub const ConformationContainer = struct {
    molecular_container: *MolecularContainer,
    name: []const u8,
    parameters: *const Parameters,
    atoms: std.ArrayList(*Atom) = .empty,
    groups: GroupList = .empty,
    chains: std.ArrayList([]const u8) = .empty,
    non_covalently_coupled_groups: bool = false,

    pub fn create(mc: *MolecularContainer, name: []const u8) !*ConformationContainer {
        const c = try mc.gpa().create(ConformationContainer);
        c.* = .{ .molecular_container = mc, .name = name, .parameters = mc.parameters };
        return c;
    }

    fn gpa(self: *const ConformationContainer) Allocator {
        return self.molecular_container.gpa();
    }

    /// Generate molecular groups needed for calculating pKa values.
    pub fn extractGroups(self: *ConformationContainer) !void {
        const env = self.molecular_container.env();
        const heavy = try self.getNonHydrogenAtoms();
        for (heavy) |atom| {
            const group: ?*Group = if (!atom.groups_extracted) try group_mod.isGroup(env, atom) else atom.group;
            if (group) |g| try self.setupAndAddGroup(g);
        }
    }

    fn setupAndAddGroup(self: *ConformationContainer, group: *Group) !void {
        try self.initGroup(group);
        try self.groups.append(self.gpa(), group);
    }

    fn initGroup(self: *ConformationContainer, group: *Group) !void {
        group.parameters = self.parameters;
        try group.setup(self.molecular_container.env());
        if (self.molecular_container.options.titrate_only) |titrate_only| {
            const atom = group.atom;
            var found = false;
            for (titrate_only) |r| {
                if (std.mem.eql(u8, r.chain, atom.chain_id) and r.resnum == atom.res_num and std.mem.eql(u8, r.inscode, atom.icode)) {
                    found = true;
                    break;
                }
            }
            if (!found) {
                group.titratable = false;
                if (std.mem.eql(u8, group.residue_type, "CYS")) group.exclude_cys_from_results = true;
            }
        }
    }

    /// Find covalently coupled groups (and set common charge centres).
    pub fn findCovalentlyCoupledGroups(self: *ConformationContainer) !void {
        const titratable = try self.getTitratableGroups();
        for (titratable) |group| {
            var bonded: std.ArrayList(*Group) = .empty;
            try self.findBondedTitratableGroups(group.atom, 1, group.atom, &bonded);
            for (bonded.items) |bond_group| {
                if (Group.containsEq(group.covalently_coupled_groups.items, bond_group)) continue;
                if (std.mem.eql(u8, bond_group.atom.sybyl_type, group.atom.sybyl_type)) {
                    try group.coupleCovalently(self.gpa(), bond_group);
                }
            }
        }
        if (self.parameters.common_charge_centre != 0) try self.setCommonChargeCentres();
    }

    fn setCommonChargeCentres(self: *ConformationContainer) !void {
        var systems = try self.getCoupledSystems(try self.getCovalentlyCoupledGroups(), .covalent);
        for (systems.items) |system| {
            var c = [3]f64{ system.items[0].x, system.items[0].y, system.items[0].z };
            for (system.items[1..]) |g| {
                c = .{ c[0] + g.x, c[1] + g.y, c[2] + g.z };
            }
            const n: f64 = @floatFromInt(system.items.len);
            c = .{ c[0] / n, c[1] / n, c[2] / n };
            for (system.items) |g| {
                g.x = c[0];
                g.y = c[1];
                g.z = c[2];
                g.common_charge_centre = true;
            }
        }
        systems.deinit(self.gpa());
    }

    /// Find bonded titratable groups (a set; identity semantics).
    fn findBondedTitratableGroups(self: *ConformationContainer, atom: *Atom, num_bonds: i64, original_atom: *Atom, res: *std.ArrayList(*Group)) !void {
        const max_bonds: i64 = @intFromFloat(self.parameters.coupling_max_number_of_bonds);
        for (atom.bonded_atoms.items) |bond_atom| {
            if (bond_atom == original_atom) continue;
            if (bond_atom.group) |g| {
                if (g.titratable and num_bonds <= max_bonds) {
                    var present = false;
                    for (res.items) |x| if (x == g) {
                        present = true;
                    };
                    if (!present) try res.append(self.gpa(), g);
                }
            }
            if (num_bonds < max_bonds) {
                try self.findBondedTitratableGroups(bond_atom, num_bonds + 1, original_atom, res);
            }
        }
    }

    pub fn findNonCovalentlyCoupledGroups(self: *ConformationContainer) !void {
        for (try self.getTitratableGroups()) |g| {
            if (g.non_covalently_coupled_groups.items.len > 0) self.non_covalently_coupled_groups = true;
        }
        try coupled_groups.identifyNonCovalentlyCoupledGroups(self);
        for (try self.getTitratableGroups()) |g| {
            if (g.non_covalently_coupled_groups.items.len > 0) self.non_covalently_coupled_groups = true;
        }
    }

    /// Calculate pKas for this conformation.
    pub fn calculatePka(self: *ConformationContainer) !void {
        const params = self.parameters;
        const gpa_ = self.gpa();
        // calculate desolvation
        for (try self.getTitratableGroups()) |g| try energy.radialVolumeDesolvation(self, params, g);
        for (try self.getIons()) |g| try energy.radialVolumeDesolvation(self, params, g);
        // calculate backbone interactions
        try determinants.setBackboneDeterminants(gpa_, params, try self.getTitratableGroups(), try self.getBackboneGroups());
        // setting ion determinants
        try determinants.setIonDeterminants(self, params);
        // calculating the back-bone reorganization/desolvation term
        try energy.backboneReorganization(self);
        // setting remaining non-iterative and iterative side-chain & Coulomb
        // interaction determinants
        try determinants.setDeterminants(gpa_, params, try self.getSidechainGroups());
        // calculating the total pKa values
        for (self.groups.items) |g| g.calculateTotalPka();
        // take coupling effects into account
        const penalised_labels = try self.couplingEffects();
        if (params.remove_penalised_group != 0 and penalised_labels.len > 0) {
            for (try self.getTitratableGroups()) |g| g.removeDeterminants(penalised_labels);
            for (self.groups.items) |g| g.calculateTotalPka();
        }
    }

    /// Penalize groups based on coupling effects.
    fn couplingEffects(self: *ConformationContainer) ![]const []const u8 {
        var penalised: std.ArrayList([]const u8) = .empty;
        var systems = try self.getCoupledSystems(try self.getCovalentlyCoupledGroups(), .covalent);
        for (systems.items) |system| {
            const all = system.items;
            if (self.parameters.shared_determinants != 0) try self.shareDeterminants(all);
            // find the group that has the highest pKa value (first maximum)
            var first_group = all[0];
            for (all[1..]) |g| {
                if (g.pka_value > first_group.pka_value) first_group = g;
            }
            if (first_group.charge < 0) {
                var min_group = all[0];
                for (all[1..]) |g| {
                    if (g.pka_value < min_group.pka_value) min_group = g;
                }
                first_group.coupled_titrating_group = min_group;
                try penalised.append(self.gpa(), first_group.label);
            } else {
                for (all) |g| {
                    if (g.eq(first_group)) continue;
                    g.coupled_titrating_group = first_group;
                    try penalised.append(self.gpa(), g.label);
                }
            }
        }
        systems.deinit(self.gpa());
        return penalised.items;
    }

    fn shareDeterminants(self: *ConformationContainer, groups: []const *Group) !void {
        for (group_mod.det_types) |t| {
            var keys: std.ArrayList(*Group) = .empty;
            var vals: std.ArrayList(f64) = .empty;
            for (groups) |g| {
                for (g.dets(t).items) |d| {
                    var idx: ?usize = null;
                    for (keys.items, 0..) |k, i| if (k == d.group) {
                        idx = i;
                    };
                    if (idx) |i| {
                        // max(det.value, current, key=abs) -> first maximal
                        if (!(@abs(vals.items[i]) > @abs(d.value))) vals.items[i] = d.value;
                    } else {
                        try keys.append(self.gpa(), d.group);
                        try vals.append(self.gpa(), d.value);
                    }
                }
            }
            for (keys.items, vals.items) |k, v| {
                const nd = Determinant.init(k, v);
                for (groups) |g| try g.setDeterminant(self.gpa(), nd, t);
            }
        }
    }

    pub const CouplingKind = enum { covalent, non_covalent };

    /// Yields coupled systems. PROPKA iterates a Python `set` here, whose
    /// order depends on object addresses; this port uses list order. The
    /// order only matters for exact ties in pKa values.
    pub fn getCoupledSystems(self: *ConformationContainer, groups_in: []const *Group, kind: CouplingKind) !std.ArrayList(std.ArrayList(*Group)) {
        const g = self.gpa();
        var remaining: std.ArrayList(*Group) = .empty;
        for (groups_in) |x| {
            var present = false;
            for (remaining.items) |y| if (x == y) {
                present = true;
            };
            if (!present) try remaining.append(g, x);
        }
        var out: std.ArrayList(std.ArrayList(*Group)) = .empty;
        while (remaining.items.len > 0) {
            var system: std.ArrayList(*Group) = .empty;
            try getACoupledSystemOfGroups(g, remaining.items[0], &system, kind);
            var i: usize = 0;
            while (i < remaining.items.len) {
                var in_sys = false;
                for (system.items) |s| if (s == remaining.items[i]) {
                    in_sys = true;
                };
                if (in_sys) _ = remaining.orderedRemove(i) else i += 1;
            }
            try out.append(g, system);
        }
        return out;
    }

    fn getACoupledSystemOfGroups(g: Allocator, new_group: *Group, coupled: *std.ArrayList(*Group), kind: CouplingKind) !void {
        try coupled.append(g, new_group);
        const list = switch (kind) {
            .covalent => new_group.covalently_coupled_groups.items,
            .non_covalent => new_group.non_covalently_coupled_groups.items,
        };
        for (list) |cg| {
            var present = false;
            for (coupled.items) |x| if (x == cg) {
                present = true;
            };
            if (!present) try getACoupledSystemOfGroups(g, cg, coupled, kind);
        }
    }

    pub fn calculateFoldingEnergy(self: *ConformationContainer, ph: f64, reference: []const u8) f64 {
        var ddg: f64 = 0.0;
        for (self.groups.items) |g| ddg += g.calculateFoldingEnergy(ph, reference);
        return ddg;
    }

    pub const Charge = struct { unfolded: f64, folded: f64 };

    pub fn calculateCharge(self: *ConformationContainer, ph: f64) Charge {
        var unfolded: f64 = 0.0;
        var folded: f64 = 0.0;
        for (self.groups.items) |g| {
            if (!g.titratable) continue;
            unfolded += g.calculateCharge(ph, false);
            folded += g.calculateCharge(ph, true);
        }
        return .{ .unfolded = unfolded, .folded = folded };
    }

    fn filterGroups(self: *ConformationContainer, comptime pred: fn (*ConformationContainer, *Group) bool) ![]*Group {
        var out: GroupList = .empty;
        for (self.groups.items) |g| if (pred(self, g)) try out.append(self.gpa(), g);
        return out.items;
    }

    fn isBackbone(_: *ConformationContainer, g: *Group) bool {
        return std.mem.indexOf(u8, g.type, "BB") != null;
    }
    pub fn getBackboneGroups(self: *ConformationContainer) ![]*Group {
        return self.filterGroups(isBackbone);
    }

    fn isSidechain(_: *ConformationContainer, g: *Group) bool {
        return std.mem.indexOf(u8, g.type, "BB") == null and !g.atom.cysteine_bridge;
    }
    pub fn getSidechainGroups(self: *ConformationContainer) ![]*Group {
        return self.filterGroups(isSidechain);
    }

    fn isCovCoupled(_: *ConformationContainer, g: *Group) bool {
        return g.covalently_coupled_groups.items.len > 0;
    }
    pub fn getCovalentlyCoupledGroups(self: *ConformationContainer) ![]*Group {
        return self.filterGroups(isCovCoupled);
    }

    fn isNonCovCoupled(_: *ConformationContainer, g: *Group) bool {
        return g.non_covalently_coupled_groups.items.len > 0;
    }
    pub fn getNonCovalentlyCoupledGroups(self: *ConformationContainer) ![]*Group {
        return self.filterGroups(isNonCovCoupled);
    }

    fn isBBC(_: *ConformationContainer, g: *Group) bool {
        return std.mem.eql(u8, g.type, "BBC");
    }
    pub fn getBackboneCoGroups(self: *ConformationContainer) ![]*Group {
        return self.filterGroups(isBBC);
    }

    fn isTitratable(_: *ConformationContainer, g: *Group) bool {
        return g.titratable;
    }
    pub fn getTitratableGroups(self: *ConformationContainer) ![]*Group {
        return self.filterGroups(isTitratable);
    }

    fn isForCalculations(_: *ConformationContainer, g: *Group) bool {
        return g.useInCalculations();
    }
    pub fn getGroupsForCalculations(self: *ConformationContainer) ![]*Group {
        return self.filterGroups(isForCalculations);
    }

    fn isBackboneReorganisation(self: *ConformationContainer, g: *Group) bool {
        return Parameters.inList(self.parameters.backbone_reorganisation_list, g.residue_type) and !g.atom.cysteine_bridge;
    }
    pub fn getBackboneReorganisationGroups(self: *ConformationContainer) ![]*Group {
        return self.filterGroups(isBackboneReorganisation);
    }

    fn isIon(self: *ConformationContainer, g: *Group) bool {
        return self.parameters.ions.contains(g.residue_type);
    }
    pub fn getIons(self: *ConformationContainer) ![]*Group {
        return self.filterGroups(isIon);
    }

    pub fn addAtom(self: *ConformationContainer, atom: *Atom) !void {
        const g = self.gpa();
        try self.atoms.append(g, atom);
        if (atom.conformation_container == null) atom.conformation_container = self;
        for (self.chains.items) |c| {
            if (std.mem.eql(u8, c, atom.chain_id)) return;
        }
        try self.chains.append(g, atom.chain_id);
    }

    fn copyAtom(self: *ConformationContainer, atom: *Atom) !void {
        const new_atom = try atom.makeCopy(self.gpa());
        try self.atoms.append(self.gpa(), new_atom);
        new_atom.conformation_container = self;
    }

    pub fn getNonHydrogenAtoms(self: *ConformationContainer) ![]*Atom {
        var out: std.ArrayList(*Atom) = .empty;
        for (self.atoms.items) |a| if (!a.isElement("H")) try out.append(self.gpa(), a);
        return out.items;
    }

    /// Adds atoms which are missing from this container.
    pub fn topUpFromAtoms(self: *ConformationContainer, other_atoms: []const *Atom) !void {
        const g = self.gpa();
        var my_labels: std.StringHashMapUnmanaged(void) = .empty;
        for (self.atoms.items) |a| try my_labels.put(g, a.residue_label, {});
        const ResKey = struct { chain: []const u8, res_num: i64 };
        var res_names: std.ArrayList(struct { key: ResKey, name: []const u8 }) = .empty;
        const find = struct {
            fn f(list: anytype, chain: []const u8, num: i64) ?usize {
                for (list.items, 0..) |e, i| {
                    if (e.key.res_num == num and std.mem.eql(u8, e.key.chain, chain)) return i;
                }
                return null;
            }
        }.f;
        for (self.atoms.items) |a| {
            if (find(&res_names, a.chain_id, a.res_num)) |i| {
                res_names.items[i].name = a.res_name;
            } else {
                try res_names.append(g, .{ .key = .{ .chain = a.chain_id, .res_num = a.res_num }, .name = a.res_name });
            }
        }
        for (other_atoms) |atom| {
            if (my_labels.contains(atom.residue_label)) continue;
            const existing = blk: {
                if (find(&res_names, atom.chain_id, atom.res_num)) |i| break :blk res_names.items[i].name;
                try res_names.append(g, .{ .key = .{ .chain = atom.chain_id, .res_num = atom.res_num }, .name = atom.res_name });
                break :blk atom.res_name;
            };
            if (!std.mem.eql(u8, existing, atom.res_name)) continue;
            try self.copyAtom(atom);
        }
    }

    /// Find a group with the same residue label and type.
    pub fn findGroup(self: *ConformationContainer, group: *const Group) ?*Group {
        for (self.groups.items) |g| {
            if (std.mem.eql(u8, g.atom.residue_label, group.atom.residue_label)) {
                if (std.mem.eql(u8, g.type, group.type)) return g;
            }
        }
        return null;
    }

    pub fn setLigandAtomNames(self: *ConformationContainer) !void {
        for (self.atoms.items) |a| {
            if (a.type == .hetatm) try ligand.assignSybylType(self.gpa(), a);
        }
    }

    /// Sort atoms by `sortAtomsKey` (stable) and renumber.
    pub fn sortAtoms(self: *ConformationContainer) void {
        std.sort.block(*Atom, self.atoms.items, {}, struct {
            fn lt(_: void, a: *Atom, b: *Atom) bool {
                return sortAtomsKey(a) < sortAtomsKey(b);
            }
        }.lt);
        for (self.atoms.items, 0..) |a, i| a.numb = @intCast(i + 1);
    }

    pub fn sortAtomsKey(atom: *const Atom) f64 {
        var key: f64 = @as(f64, @floatFromInt(atom.chain_id[0])) * UNICODE_MULTIPLIER;
        key += @as(f64, @floatFromInt(atom.res_num)) * RESIDUE_MULTIPLIER;
        if (atom.name.len > atom.element.len) key += @floatFromInt(atom.name[atom.element.len]);
        return key;
    }
};
