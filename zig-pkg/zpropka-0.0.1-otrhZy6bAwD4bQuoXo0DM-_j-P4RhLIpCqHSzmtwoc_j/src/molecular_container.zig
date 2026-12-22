//! Ported from propka/molecular_container.py and propka/hydrogens.py
//! (`setup_bonding_and_protonation`) (PROPKA 3.5.1, LGPL-2.1).
//!
//! Molecular container for storing all contents of PDB files.

const std = @import("std");
const pm = @import("pymath.zig");
const Allocator = std.mem.Allocator;
const Atom = @import("atom.zig").Atom;
const group_mod = @import("group.zig");
const Group = group_mod.Group;
const Parameters = @import("parameters.zig").Parameters;
const Protonate = @import("protonate.zig").Protonate;
const BondMaker = @import("bonds.zig").BondMaker;
const ConformationContainer = @import("conformation_container.zig").ConformationContainer;
const lib = @import("lib.zig");

pub const MolecularContainer = struct {
    arena: *std.heap.ArenaAllocator,
    parameters: *const Parameters,
    options: lib.Options,
    protonator: Protonate,
    name: []const u8 = "",
    conformation_names: std.ArrayList([]const u8) = .empty,
    conformations: std.StringArrayHashMapUnmanaged(*ConformationContainer) = .empty,

    /// Create a container. All memory is owned by an internal arena and
    /// released by `deinit`.
    pub fn create(child: Allocator, parameters: *const Parameters, options: lib.Options) !*MolecularContainer {
        const arena = try child.create(std.heap.ArenaAllocator);
        arena.* = std.heap.ArenaAllocator.init(child);
        errdefer {
            arena.deinit();
            child.destroy(arena);
        }
        const a = arena.allocator();
        const mc = try a.create(MolecularContainer);
        mc.* = .{
            .arena = arena,
            .parameters = parameters,
            .options = options,
            .protonator = try Protonate.init(a),
        };
        return mc;
    }

    pub fn deinit(self: *MolecularContainer) void {
        const arena = self.arena;
        const child = arena.child_allocator;
        arena.deinit();
        child.destroy(arena);
    }

    pub fn gpa(self: *const MolecularContainer) Allocator {
        return self.arena.allocator();
    }

    pub fn env(self: *MolecularContainer) group_mod.Env {
        return .{ .gpa = self.gpa(), .params = self.parameters, .protonator = &self.protonator };
    }

    pub fn conf(self: *MolecularContainer, name: []const u8) *ConformationContainer {
        return self.conformations.get(name).?;
    }

    /// Makes sure that all atoms are present in all conformations.
    pub fn topUpConformations(self: *MolecularContainer) !void {
        const g = self.gpa();
        var ref: std.StringArrayHashMapUnmanaged(*Atom) = .empty;
        var i = self.conformation_names.items.len;
        while (i > 0) {
            i -= 1;
            for (self.conf(self.conformation_names.items[i]).atoms.items) |a| {
                try ref.put(g, a.residue_label, a);
            }
        }
        for (self.conformations.values()) |c| try c.topUpFromAtoms(ref.values());
    }

    /// hydrogens.setup_bonding_and_protonation (VersionA).
    pub fn setupBondingAndProtonation(self: *MolecularContainer) !void {
        var bm = BondMaker.init(self.gpa());
        for (self.conformation_names.items) |n| try bm.findBondsForAtomsUsingBoxes(self.conf(n).atoms.items);
        for (self.conformation_names.items) |n| try self.conf(n).setLigandAtomNames();
        for (self.conformation_names.items) |n| try bm.addPiElectronTableInfo(self.conf(n).atoms.items);
        if (self.options.protonate_all) {
            // remove all currently present hydrogen atoms, then protonate all
            for (self.conformation_names.items) |n| {
                const c = self.conf(n);
                const heavy = try c.getNonHydrogenAtoms();
                c.atoms = .fromOwnedSlice(heavy);
            }
            for (self.conformation_names.items) |n| {
                const heavy = try self.conf(n).getNonHydrogenAtoms();
                for (heavy) |a| try self.protonator.protonateAtom(a);
            }
        }
    }

    pub fn extractGroups(self: *MolecularContainer) !void {
        for (self.conformation_names.items) |n| try self.conf(n).extractGroups();
    }

    pub fn findCovalentlyCoupledGroups(self: *MolecularContainer) !void {
        for (self.conformation_names.items) |n| try self.conf(n).findCovalentlyCoupledGroups();
    }

    pub fn calculatePka(self: *MolecularContainer) !void {
        for (self.conformation_names.items) |n| try self.conf(n).calculatePka();
        for (self.conformation_names.items) |n| try self.conf(n).findNonCovalentlyCoupledGroups();
        try self.averageOfConformations();
    }

    fn averageOfConformations(self: *MolecularContainer) !void {
        const g = self.gpa();
        const first = self.conf(self.conformation_names.items[0]);
        const avr = try ConformationContainer.create(self, "average");
        avr.parameters = first.parameters;
        for (try first.getGroupsForCalculations()) |group| {
            const avr_group = try group.clone(g);
            for (self.conformation_names.items) |n| {
                if (self.conf(n).findGroup(group)) |to_add| {
                    try avr_group.iadd(g, to_add);
                }
                // else: PROPKA logs a warning
            }
            avr_group.divide(@floatFromInt(self.conformation_names.items.len));
            try avr.groups.append(g, avr_group);
        }
        for (self.conformations.values()) |c| {
            if (c.non_covalently_coupled_groups) avr.non_covalently_coupled_groups = true;
        }
        avr.chains = first.chains;
        try self.conformations.put(g, "AVR", avr);
    }

    pub const FoldingProfile = struct {
        profile: []const [2]f64,
        opt: struct { ph: ?f64, dg: f64 },
        range_80pct: ?[2]f64,
        stability_range: ?[2]f64,
    };

    pub fn getFoldingProfile(self: *MolecularContainer, conformation: []const u8, reference: []const u8, grid: [3]f64) !FoldingProfile {
        const g = self.gpa();
        var profile: std.ArrayList([2]f64) = .empty;
        var it = lib.GridIterator.init(grid[0], grid[1], grid[2]);
        const c = self.conf(conformation);
        while (it.next()) |ph| {
            const ddg = c.calculateFoldingEnergy(ph, reference);
            try profile.append(g, .{ ph, ddg });
        }
        // find optimum: opt = min(opt, point, key=dg) starting from (None, 1e6)
        var opt_ph: ?f64 = null;
        var opt_dg: f64 = 1e6;
        for (profile.items) |p| {
            if (p[1] < opt_dg) {
                opt_ph = p[0];
                opt_dg = p[1];
            }
        }
        var range_80pct: ?[2]f64 = null;
        {
            var lo: ?f64 = null;
            var hi: ?f64 = null;
            for (profile.items) |p| {
                if (p[1] < 0.8 * opt_dg) {
                    if (lo == null or p[0] < lo.?) lo = p[0];
                    if (hi == null or p[0] > hi.?) hi = p[0];
                }
            }
            if (lo != null) range_80pct = .{ lo.?, hi.? };
        }
        var stability_range: ?[2]f64 = null;
        {
            var lo: ?f64 = null;
            var hi: ?f64 = null;
            for (profile.items) |p| {
                if (p[1] < 0.0) {
                    if (lo == null or p[0] < lo.?) lo = p[0];
                    if (hi == null or p[0] > hi.?) hi = p[0];
                }
            }
            if (lo != null) stability_range = .{ lo.?, hi.? };
        }
        return .{
            .profile = profile.items,
            .opt = .{ .ph = opt_ph, .dg = opt_dg },
            .range_80pct = range_80pct,
            .stability_range = stability_range,
        };
    }

    pub fn getChargeProfile(self: *MolecularContainer, conformation: []const u8, grid: [3]f64) ![]const [3]f64 {
        var out: std.ArrayList([3]f64) = .empty;
        var it = lib.GridIterator.init(grid[0], grid[1], grid[2]);
        const c = self.conf(conformation);
        while (it.next()) |ph| {
            const q = c.calculateCharge(ph);
            try out.append(self.gpa(), .{ ph, q.unfolded, q.folded });
        }
        return out.items;
    }

    /// Isoelectric points (folded, unfolded) by bisection.
    pub fn getPi(self: *MolecularContainer, conformation: []const u8) [2]f64 {
        const grid = [3]f64{ 0.0, 14.0, 1 };
        const precision: f64 = 1e-4;
        const c = self.conf(conformation);
        const start_ph = (grid[0] + grid[1]) / 2;
        var res: [2]f64 = undefined;
        for ([_]bool{ true, false }, 0..) |folded, k| {
            var ph = start_ph;
            var min_ = grid[0];
            var max_ = grid[1];
            while (true) {
                const q = c.calculateCharge(ph);
                const charge = if (folded) q.folded else q.unfolded;
                if (max_ - min_ > precision) {
                    if (charge > 0.0) min_ = ph else max_ = ph;
                    ph = (min_ + max_) / 2;
                } else break;
            }
            res[k] = ph;
        }
        return res;
    }
};
