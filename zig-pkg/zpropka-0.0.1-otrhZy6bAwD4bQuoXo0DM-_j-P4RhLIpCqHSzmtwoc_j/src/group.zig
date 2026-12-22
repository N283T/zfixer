//! Ported from propka/group.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! Data structures for groups important to PROPKA calculations. The Python
//! class hierarchy (COOGroup, HISGroup, ...) is represented by `Kind`, with
//! the per-class `setup_atoms` overrides dispatched in `setupAtoms`.

const std = @import("std");
const pm = @import("pymath.zig");
const Allocator = std.mem.Allocator;
const Atom = @import("atom.zig").Atom;
const Parameters = @import("parameters.zig").Parameters;
const Determinant = @import("determinant.zig").Determinant;
const Protonate = @import("protonate.zig").Protonate;
const ligand = @import("ligand.zig");

pub const UNK_PKA_SCALING: f64 = -1.36;

pub const Kind = enum {
    base,
    coo,
    his,
    cys,
    tyr,
    lys,
    arg,
    roh,
    ser,
    amd,
    trp,
    nterm,
    cterm,
    bbn,
    bbc,
    nar,
    nam,
    f,
    cl,
    oh,
    op,
    o3,
    o2,
    sh,
    cg,
    c2n,
    oco,
    n30,
    n31,
    n32,
    n33,
    np1,
    n1,
    ion,
    lg,
};

/// Determinant categories, in PROPKA's canonical order.
pub const DetType = enum(u2) { sidechain = 0, backbone = 1, coulomb = 2 };
pub const det_types = [_]DetType{ .sidechain, .backbone, .coulomb };

/// Shared state needed by group setup (allocator, parameters, protonator).
pub const Env = struct {
    gpa: Allocator,
    params: *const Parameters,
    protonator: *Protonate,
};

pub const Group = struct {
    kind: Kind,
    atom: *Atom,
    type: []const u8 = "",
    residue_type: []const u8,
    label: []const u8,
    determinants: [3]std.ArrayList(Determinant) = .{ .empty, .empty, .empty },
    pka_value: f64 = 0.0,
    model_pka: f64 = 0.0,
    energy_volume: f64 = 0.0,
    num_volume: f64 = 0.0,
    energy_local: f64 = 0.0,
    num_local: f64 = 0.0,
    buried: f64 = 0.0,
    x: f64 = 0.0,
    y: f64 = 0.0,
    z: f64 = 0.0,
    charge: f64 = 0.0,
    parameters: ?*const Parameters = null,
    exclude_cys_from_results: bool = false,
    interaction_atoms_for_acids: []*Atom = &.{},
    interaction_atoms_for_bases: []*Atom = &.{},
    model_pka_set: bool = false,
    intrinsic_pka: ?f64 = null,
    titratable: bool = false,
    non_covalently_coupled_groups: std.ArrayList(*Group) = .empty,
    covalently_coupled_groups: std.ArrayList(*Group) = .empty,
    coupled_titrating_group: ?*Group = null,
    common_charge_centre: bool = false,

    pub fn dets(self: *Group, t: DetType) *std.ArrayList(Determinant) {
        return &self.determinants[@backingInt(t)];
    }

    /// `Group.__init__` followed by the subclass constructor for `kind`.
    pub fn create(gpa: Allocator, atom: *Atom, kind: Kind) !*Group {
        const g = try gpa.create(Group);
        var residue_type: []const u8 = atom.res_name;
        if (atom.terminal) |t| residue_type = t;
        g.* = .{ .kind = kind, .atom = atom, .residue_type = residue_type, .label = "" };
        atom.group = g;
        // label
        var aw: std.Io.Writer.Allocating = .init(gpa);
        const w = &aw.writer;
        if (atom.type == .atom) {
            try pm.padRight(w, g.residue_type, 3);
            try pm.writeInt(w, atom.res_num, 4);
            try pm.padLeft(w, atom.chain_id, 2);
        } else if (Atom.isDnaResName(atom.res_name)) {
            // "{type:1s}{elem:1s}{name:1s}{res_num:>4d}{chain:>2s}"
            try w.writeByte(g.residue_type[1]);
            try pm.padRight(w, atom.element, 1);
            var last: []const u8 = "";
            var i: usize = atom.name.len;
            while (i > 0) : (i -= 1) {
                if (atom.name[i - 1] != '\'') {
                    last = atom.name[i - 1 .. i];
                    break;
                }
            }
            try pm.padRight(w, last, 1);
            try pm.writeInt(w, atom.res_num, 4);
            try pm.padLeft(w, atom.chain_id, 2);
        } else {
            try pm.padRight(w, g.residue_type, 3);
            try pm.padLeft(w, atom.name, 4);
            try pm.padLeft(w, atom.chain_id, 2);
        }
        g.label = try aw.toOwnedSlice();
        // subclass constructors
        g.type = switch (kind) {
            .base => "",
            .coo, .cterm => "COO",
            .his => "HIS",
            .cys => "CYS",
            .tyr => "TYR",
            .lys => "LYS",
            .arg => "ARG",
            .roh => "ROH",
            .ser => "SER",
            .amd => "AMD",
            .trp => "TRP",
            .nterm => "N+",
            .bbn => "BBN",
            .bbc => "BBC",
            .nar => "NAR",
            .nam => "NAM",
            .f => "F",
            .cl => "Cl",
            .oh => "OH",
            .op => "OP",
            .o3 => "O3",
            .o2 => "O2",
            .sh => "SH",
            .cg => "CG",
            .c2n => "C2N",
            .oco => "OCO",
            .n30 => "N30",
            .n31 => "N31",
            .n32 => "N32",
            .n33 => "N33",
            .np1 => "NP1",
            .n1 => "N1",
            .ion => "ION",
            .lg => "LG",
        };
        switch (kind) {
            .bbn, .bbc, .nar, .nam, .f, .cl, .oh, .op, .o3, .o2, .sh, .cg, .c2n, .oco, .n30, .n31, .n32, .n33, .np1, .n1, .lg => g.residue_type = g.type,
            .ion => g.residue_type = pm.strip(atom.res_name),
            else => {},
        }
        return g;
    }

    /// Python `__eq__`: protein groups compare by label, others also by
    /// residue number.
    pub fn eq(self: *const Group, other: *const Group) bool {
        if (self.atom.type == .atom) return std.mem.eql(u8, self.label, other.label);
        return std.mem.eql(u8, self.label, other.label) and self.atom.res_num == other.atom.res_num;
    }

    pub fn containsEq(list: []const *Group, g: *const Group) bool {
        for (list) |x| if (x.eq(g)) return true;
        return false;
    }

    pub fn coupleCovalently(self: *Group, gpa: Allocator, other: *Group) !void {
        if (!containsEq(self.covalently_coupled_groups.items, other)) try self.covalently_coupled_groups.append(gpa, other);
        if (!containsEq(other.covalently_coupled_groups.items, self)) try other.covalently_coupled_groups.append(gpa, self);
    }

    pub fn coupleNonCovalently(self: *Group, gpa: Allocator, other: *Group) !void {
        if (!containsEq(self.non_covalently_coupled_groups.items, other)) try self.non_covalently_coupled_groups.append(gpa, other);
        if (!containsEq(other.non_covalently_coupled_groups.items, self)) try other.non_covalently_coupled_groups.append(gpa, self);
    }

    /// `__iadd__`
    pub fn iadd(self: *Group, gpa: Allocator, other: *Group) !void {
        if (!std.mem.eql(u8, self.type, other.type)) return error.GroupTypeMismatch;
        self.pka_value += other.pka_value;
        self.num_volume += other.num_volume;
        self.energy_volume += other.energy_volume;
        self.num_local += other.num_local;
        self.energy_local += other.energy_local;
        self.buried += other.buried;
        for (det_types) |t| {
            for (other.dets(t).items) |d| try self.addDeterminant(gpa, d, t);
        }
    }

    /// Add to current and create non-present determinants.
    pub fn addDeterminant(self: *Group, gpa: Allocator, new: Determinant, t: DetType) !void {
        for (self.dets(t).items) |*own| {
            if (own.group.eq(new.group)) {
                own.value += new.value;
                return;
            }
        }
        try self.dets(t).append(gpa, Determinant.init(new.group, new.value));
    }

    /// Overwrite current and create non-present determinants.
    pub fn setDeterminant(self: *Group, gpa: Allocator, new: Determinant, t: DetType) !void {
        for (self.dets(t).items) |*own| {
            if (own.group.eq(new.group)) {
                own.value = new.value;
                return;
            }
        }
        try self.dets(t).append(gpa, Determinant.init(new.group, new.value));
    }

    /// Remove all determinants with specified labels.
    pub fn removeDeterminants(self: *Group, labels: []const []const u8) void {
        for (det_types) |t| {
            const list = self.dets(t);
            var i: usize = 0;
            while (i < list.items.len) {
                var match = false;
                for (labels) |l| {
                    if (std.mem.eql(u8, list.items[i].label, l)) {
                        match = true;
                        break;
                    }
                }
                if (match) {
                    _ = list.orderedRemove(i);
                } else i += 1;
            }
        }
    }

    /// `__truediv__` (in place, like the Python implementation).
    pub fn divide(self: *Group, value_in: f64) void {
        const value = value_in;
        self.pka_value /= value;
        self.num_volume /= value;
        self.energy_volume /= value;
        self.num_local /= value;
        self.energy_local /= value;
        self.buried /= value;
        for (det_types) |t| {
            for (self.dets(t).items) |*d| d.value /= value;
        }
    }

    pub fn clone(self: *Group, gpa: Allocator) !*Group {
        const res = try Group.create(gpa, self.atom, .base);
        res.kind = self.kind;
        res.type = self.type;
        res.residue_type = self.residue_type;
        res.model_pka = self.model_pka;
        res.coupled_titrating_group = self.coupled_titrating_group;
        res.covalently_coupled_groups = self.covalently_coupled_groups;
        res.non_covalently_coupled_groups = self.non_covalently_coupled_groups;
        res.titratable = self.titratable;
        res.exclude_cys_from_results = self.exclude_cys_from_results;
        res.charge = self.charge;
        return res;
    }

    pub fn setup(self: *Group, env: Env) !void {
        const params = self.parameters.?;
        if (params.charge.get(self.type)) |c| self.charge = c;
        if (params.ions.get(self.residue_type)) |c| self.charge = c;
        try self.setupAtoms(env);
        self.titratable = false;
        if (params.model_pkas.get(self.residue_type)) |mp| {
            if (!self.model_pka_set) {
                self.model_pka = mp;
                const key = try env.gpa.print("{s}-{s}", .{ pm.strip(self.atom.res_name), pm.strip(self.atom.name) });
                if (params.custom_model_pkas.get(key)) |cm| self.model_pka = cm;
                self.model_pka_set = true;
            }
        }
        if (self.model_pka_set and !self.atom.cysteine_bridge) self.titratable = true;
        self.exclude_cys_from_results = false;
    }

    fn setupAtoms(self: *Group, env: Env) !void {
        const gpa = env.gpa;
        const prot = env.protonator;
        switch (self.kind) {
            .coo => {
                const oxy = try self.atom.getBondedElements(gpa, "O");
                if (oxy.items.len > 0) self.setCenter(oxy.items) else self.setCenter(&.{self.atom});
                try self.setInteractionAtoms(gpa, oxy.items, oxy.items);
            },
            .his => {
                const ring_atoms = try ligand.isRingMember(gpa, self.atom);
                for (ring_atoms) |ra| try prot.protonateAtom(ra);
                if (ring_atoms.len > 0) self.setCenter(ring_atoms) else self.setCenter(&.{self.atom});
                var hydrogens: std.ArrayList(*Atom) = .empty;
                var nitrogens: std.ArrayList(*Atom) = .empty;
                for (ring_atoms) |ra| if (ra.isElement("N")) try nitrogens.append(gpa, ra);
                for (nitrogens.items) |n| {
                    const hs = try n.getBondedElements(gpa, "H");
                    try hydrogens.appendSlice(gpa, hs.items);
                }
                try self.setInteractionAtoms(gpa, try concat(gpa, hydrogens.items, nitrogens.items), nitrogens.items);
            },
            .arg => {
                self.setCenter(&.{self.atom});
                const nitrogens = try self.atom.getBondedElements(gpa, "N");
                for (nitrogens.items) |n| try prot.protonateAtom(n);
                var hydrogens: std.ArrayList(*Atom) = .empty;
                for (nitrogens.items) |n| {
                    const hs = try n.getBondedElements(gpa, "H");
                    try hydrogens.appendSlice(gpa, hs.items);
                }
                try self.setInteractionAtoms(gpa, try concat(gpa, nitrogens.items, hydrogens.items), nitrogens.items);
            },
            .amd => {
                const the_oxygen = try self.atom.getBondedElements(gpa, "O");
                const the_nitrogen = try self.atom.getBondedElements(gpa, "N");
                if (!(the_oxygen.items.len > 0 and the_nitrogen.items.len > 0)) {
                    self.setCenter(&.{self.atom});
                    return;
                }
                try prot.protonateAtom(the_nitrogen.items[0]);
                const the_hydrogens = try the_nitrogen.items[0].getBondedElements(gpa, "H");
                self.setCenter(try concat(gpa, the_oxygen.items, the_nitrogen.items));
                try self.setInteractionAtoms(gpa, try concat(gpa, the_nitrogen.items, the_hydrogens.items), the_oxygen.items);
            },
            .trp => {
                self.setCenter(&.{self.atom});
                try prot.protonateAtom(self.atom);
                const h = try self.atom.getBondedElements(gpa, "H");
                try self.setInteractionAtoms(gpa, try concat(gpa, h.items, &.{self.atom}), &.{self.atom});
            },
            .cterm => {
                const the_carbons = try self.atom.getBondedElements(gpa, "C");
                if (the_carbons.items.len == 0) {
                    self.setCenter(&.{self.atom});
                } else {
                    var others = try the_carbons.items[0].getBondedElements(gpa, "O");
                    for (others.items, 0..) |o, i| {
                        if (o == self.atom) {
                            _ = others.orderedRemove(i);
                            break;
                        }
                    }
                    const the_oxygens = try concat(gpa, &.{self.atom}, others.items);
                    self.setCenter(the_oxygens);
                    try self.setInteractionAtoms(gpa, the_oxygens, the_oxygens);
                }
            },
            .bbn, .nar, .nam, .oh => {
                try prot.protonateAtom(self.atom);
                const h = try self.atom.getBondedElements(gpa, "H");
                self.setCenter(&.{self.atom});
                const ia = try concat(gpa, h.items, &.{self.atom});
                try self.setInteractionAtoms(gpa, ia, ia);
            },
            .bbc => {
                const o = try self.atom.getBondedElements(gpa, "O");
                self.setCenter(&.{self.atom});
                try self.setInteractionAtoms(gpa, o.items, o.items);
            },
            .op => {
                try prot.protonateAtom(self.atom);
                self.setCenter(&.{self.atom});
                try self.setInteractionAtoms(gpa, &.{self.atom}, &.{self.atom});
            },
            .cg => {
                const ns = try self.atom.getBondedElements(gpa, "N");
                self.setCenter(&.{self.atom});
                var hs: std.ArrayList(*Atom) = .empty;
                for (ns.items) |n| {
                    try prot.protonateAtom(n);
                    const h = try n.getBondedElements(gpa, "H");
                    try hs.appendSlice(gpa, h.items);
                }
                try self.setInteractionAtoms(gpa, try concat(gpa, hs.items, ns.items), ns.items);
            },
            .c2n => {
                const all_ns = try self.atom.getBondedElements(gpa, "N");
                var ns: std.ArrayList(*Atom) = .empty;
                for (all_ns.items) |n| if (n.countBondedHeavyAtoms() == 1) try ns.append(gpa, n);
                self.setCenter(&.{self.atom});
                var hs: std.ArrayList(*Atom) = .empty;
                for (ns.items) |n| {
                    try prot.protonateAtom(n);
                    const h = try n.getBondedElements(gpa, "H");
                    try hs.appendSlice(gpa, h.items);
                }
                try self.setInteractionAtoms(gpa, try concat(gpa, hs.items, ns.items), ns.items);
            },
            .oco => {
                const oxy = try self.atom.getBondedElements(gpa, "O");
                self.setCenter(oxy.items);
                try self.setInteractionAtoms(gpa, oxy.items, oxy.items);
            },
            .n30, .n31, .n32, .n33, .np1 => {
                try prot.protonateAtom(self.atom);
                const h = try self.atom.getBondedElements(gpa, "H");
                self.setCenter(&.{self.atom});
                try self.setInteractionAtoms(gpa, try concat(gpa, h.items, &.{self.atom}), &.{self.atom});
            },
            else => {
                // Group.setup_atoms
                self.setCenter(&.{self.atom});
                try self.setInteractionAtoms(gpa, &.{self.atom}, &.{self.atom});
            },
        }
    }

    fn setInteractionAtoms(self: *Group, gpa: Allocator, for_acids: []const *Atom, for_bases: []const *Atom) !void {
        for (for_acids) |a| a.setGroupType(self.type);
        for (for_bases) |a| a.setGroupType(self.type);
        self.interaction_atoms_for_acids = try gpa.dupe(*Atom, for_acids);
        self.interaction_atoms_for_bases = try gpa.dupe(*Atom, for_bases);
        // PROPKA checks the expected interaction atom counts here and only
        // logs warnings; that does not affect results.
    }

    pub fn getInteractionAtoms(self: *const Group, interacting: *const Group) []*Atom {
        const params = self.parameters.?;
        if (Parameters.inList(params.base_list, interacting.residue_type)) return self.interaction_atoms_for_bases;
        return self.interaction_atoms_for_acids;
    }

    fn setCenter(self: *Group, atoms: []const *Atom) void {
        // PROPKA raises ValueError for an empty list; groups are always
        // constructed with at least one atom here except OCO with no O.
        if (atoms.len == 0) return;
        self.x = 0.0;
        self.y = 0.0;
        self.z = 0.0;
        for (atoms) |a| {
            self.x += a.x;
            self.y += a.y;
            self.z += a.z;
        }
        const n: f64 = @floatFromInt(atoms.len);
        self.x /= n;
        self.y /= n;
        self.z /= n;
    }

    pub fn calculateTotalPka(self: *Group) void {
        if (self.atom.cysteine_bridge) {
            self.pka_value = 99.99;
            return;
        }
        self.pka_value = self.model_pka + self.energy_volume + self.energy_local;
        for (det_types) |t| {
            for (self.dets(t).items) |d| self.pka_value += d.value;
        }
    }

    pub fn calculateIntrinsicPka(self: *Group) void {
        var back_bone: f64 = 0.0;
        for (self.dets(.backbone).items) |d| back_bone += d.value;
        var side_chain: f64 = 0.0;
        const charged = [_][]const u8{ "ASP", "GLU", "LYS", "ARG", "HIS", "CYS", "TYR", "C- ", "N+ " };
        for (self.dets(.sidechain).items) |d| {
            const prefix = pm.slice(d.label, 0, 3);
            var is_charged = false;
            for (charged) |c| {
                if (std.mem.eql(u8, prefix, c)) is_charged = true;
            }
            if (!is_charged) side_chain += d.value;
        }
        self.intrinsic_pka = self.model_pka + self.energy_volume + self.energy_local + back_bone + side_chain;
    }

    /// Electrostatic energy of this residue at the specified pH.
    pub fn calculateFoldingEnergy(self: *Group, ph: f64, reference: []const u8) f64 {
        if (!self.titratable) return 0.00;
        var ddg_neutral: f64 = 0.00;
        if (std.mem.eql(u8, reference, "neutral") and self.charge > 0.00) {
            var pka_prime = self.pka_value;
            for (self.dets(.coulomb).items) |d| {
                if (d.value > 0.00) pka_prime -= d.value;
            }
            ddg_neutral = UNK_PKA_SCALING * (pka_prime - self.model_pka);
        }
        var dpka = ph - self.pka_value;
        var conc_ratio = pm.pyPow(10, dpka);
        const q_pro = pm.pyLog10(1 + conc_ratio);
        dpka = ph - self.model_pka;
        conc_ratio = pm.pyPow(10, dpka);
        const q_mod = pm.pyLog10(1 + conc_ratio);
        const ddg_low = UNK_PKA_SCALING * (q_pro - q_mod);
        return ddg_neutral + ddg_low;
    }

    pub fn calculateCharge(self: *const Group, ph: f64, folded: bool) f64 {
        const q_dpka = if (!folded) self.charge * (self.model_pka - ph) else self.charge * (self.pka_value - ph);
        const conc_ratio = pm.pyPow(10, q_dpka);
        return self.charge * (conc_ratio / (1.0 + conc_ratio));
    }

    pub fn useInCalculations(self: *const Group) bool {
        return self.titratable or (std.mem.eql(u8, self.residue_type, "CYS") and !self.exclude_cys_from_results);
    }

    // ---- output helpers -------------------------------------------------

    pub fn writeDeterminantString(self: *Group, w: *std.Io.Writer, remove_penalised_group: bool) !void {
        if (self.coupled_titrating_group != null and remove_penalised_group) return;
        const n_sc = self.dets(.sidechain).items.len;
        const n_bb = self.dets(.backbone).items.len;
        const n_cl = self.dets(.coulomb).items.len;
        const n_lines = @max(@max(@as(usize, 1), n_sc), @max(n_bb, n_cl));
        for (0..n_lines) |line_number| {
            try w.writeAll(self.label);
            if (line_number == 0) {
                try w.writeByte(' ');
                try pm.writeFixed(w, self.pka_value, 6, 2);
                try w.writeByte(if (self.non_covalently_coupled_groups.items.len > 0) '*' else ' ');
                try w.writeByte(' ');
                try pm.writeInt(w, @intFromFloat(@trunc(100.0 * self.buried)), 4);
                try w.writeAll(" %");
                try w.writeByte(' ');
                try w.writeByte(' ');
                try pm.writeFixed(w, self.energy_volume, 6, 2);
                try w.writeByte(' ');
                try pm.writeInt(w, @intFromFloat(@trunc(self.num_volume)), 4);
                try w.writeByte(' ');
                try pm.writeFixed(w, self.energy_local, 6, 2);
                try w.writeByte(' ');
                try pm.writeInt(w, @intFromFloat(@trunc(self.num_local)), 4);
            } else {
                try w.splatByteAll(' ', 40);
            }
            for (det_types) |t| {
                const list = self.dets(t).items;
                if (line_number >= list.len) {
                    try w.writeAll("    0.00 XXX   0 X");
                } else {
                    try pm.writeFixed(w, list[line_number].value, 8, 2);
                    try w.writeByte(' ');
                    try w.writeAll(list[line_number].label);
                }
            }
            try w.writeByte('\n');
        }
        try w.writeByte('\n');
    }

    pub fn writeSummaryString(self: *Group, w: *std.Io.Writer, remove_penalised_group: bool) !void {
        if (self.coupled_titrating_group != null and remove_penalised_group) return;
        const ligand_type: []const u8 = if (self.atom.type == .hetatm) self.type else "";
        try w.writeAll("   ");
        try pm.padLeft(w, self.label, 9);
        try w.writeByte(' ');
        try pm.writeFixed(w, self.pka_value, 8, 2);
        try w.writeByte(' ');
        try pm.writeFixed(w, self.model_pka, 10, 2);
        try w.writeByte(' ');
        try pm.padLeft(w, ligand_type, 18);
        try w.writeAll("   ");
        if (self.coupled_titrating_group) |ctg| {
            try w.print(" NB: Discarded due to coupling with {s}", .{ctg.label});
        }
        try w.writeByte('\n');
    }
};

fn concat(gpa: Allocator, a: []const *Atom, b: []const *Atom) ![]*Atom {
    const out = try gpa.alloc(*Atom, a.len + b.len);
    @memcpy(out[0..a.len], a);
    @memcpy(out[a.len..], b);
    return out;
}

/// Identify whether the atom belongs to a group.
pub fn isGroup(env: Env, atom: *Atom) !?*Group {
    atom.groups_extracted = true;
    if (try isProteinGroup(env, atom)) |g| return g;
    if (try isIonGroup(env, atom)) |g| return g;
    const lt = env.params.ligand_typing;
    if (std.mem.eql(u8, lt, "groups")) {
        if (try isLigandGroupByGroups(env, atom)) |g| return g;
    } else if (std.mem.eql(u8, lt, "sybyl")) {
        // no ligand groups
    } else {
        // 'marvin' ligand typing is not supported by this port.
        return error.UnsupportedLigandTyping;
    }
    return null;
}

fn isProteinGroup(env: Env, atom: *Atom) !?*Group {
    const gpa = env.gpa;
    if (atom.type != .atom) return null;
    if (atom.terminal) |t| {
        if (std.mem.eql(u8, t, "N+")) return try Group.create(gpa, atom, .nterm);
        if (std.mem.eql(u8, t, "C-")) return try Group.create(gpa, atom, .cterm);
    }
    if (atom.isName("N")) {
        if (!std.mem.eql(u8, atom.res_name, "PRO")) return try Group.create(gpa, atom, .bbn);
    }
    if (atom.isName("C")) {
        if (atom.countBondedElements("O") == 1) return try Group.create(gpa, atom, .bbc);
    }
    const key = try gpa.print("{s}-{s}", .{ atom.res_name, atom.name });
    if (env.params.protein_group_mapping.get(key)) |cls| {
        const map = std.StaticStringMap(Kind).initComptime(.{
            .{ "COO", .coo }, .{ "HIS", .his }, .{ "CYS", .cys }, .{ "TYR", .tyr },
            .{ "LYS", .lys }, .{ "ARG", .arg }, .{ "ROH", .roh }, .{ "SER", .ser },
            .{ "AMD", .amd }, .{ "TRP", .trp }, .{ "NAR", .nar }, .{ "NAM", .nam },
            .{ "OH", .oh },   .{ "OP", .op },   .{ "O3", .o3 },   .{ "O2", .o2 },
            .{ "SH", .sh },   .{ "CG", .cg },   .{ "C2N", .c2n }, .{ "OCO", .oco },
            .{ "N30", .n30 }, .{ "N31", .n31 }, .{ "N32", .n32 }, .{ "N33", .n33 },
            .{ "NP1", .np1 }, .{ "N1", .n1 },   .{ "F", .f },     .{ "Cl", .cl },
        });
        const kind = map.get(cls) orelse return error.UnknownGroupClass;
        return try Group.create(gpa, atom, kind);
    }
    return null;
}

fn isIonGroup(env: Env, atom: *Atom) !?*Group {
    if (env.params.ions.contains(pm.strip(atom.res_name))) return try Group.create(env.gpa, atom, .ion);
    return null;
}

fn isLigandGroupByGroups(env: Env, atom: *Atom) !?*Group {
    const gpa = env.gpa;
    if (atom.type != .hetatm) return null;
    try env.protonator.protonateAtom(atom);
    const st = atom.sybyl_type;
    const eql = std.mem.eql;
    if (eql(u8, st, "N.ar")) {
        if (atom.countBondedHeavyAtoms() == 2) return try Group.create(gpa, atom, .nar);
    }
    if (eql(u8, st, "N.am")) return try Group.create(gpa, atom, .nam);
    if (eql(u8, st, "N.3") or eql(u8, st, "N.4")) {
        switch (atom.countBondedHeavyAtoms()) {
            0 => return try Group.create(gpa, atom, .n30),
            1 => return try Group.create(gpa, atom, .n31),
            2 => return try Group.create(gpa, atom, .n32),
            3 => return try Group.create(gpa, atom, .n33),
            else => {},
        }
    }
    if (eql(u8, st, "N.1")) return try Group.create(gpa, atom, .n1);
    if (eql(u8, st, "N.pl3")) {
        const bonded_carbons = try atom.getBondedElements(gpa, "C");
        if (bonded_carbons.items.len == 1) {
            if (bonded_carbons.items[0].countBondedElements("N") == 1) return try Group.create(gpa, atom, .np1);
        }
    }
    if (eql(u8, st, "C.2")) {
        const bonded_nitrogens = try atom.getBondedElements(gpa, "N");
        var npls: usize = 0;
        for (bonded_nitrogens.items) |n| {
            if (eql(u8, n.sybyl_type, "N.pl3") and n.countBondedHeavyAtoms() == 1) npls += 1;
        }
        if (npls == 2) {
            var max_two: usize = 0;
            for (bonded_nitrogens.items) |n| {
                if (n.countBondedHeavyAtoms() < 3) max_two += 1;
            }
            if (max_two == 2) return try Group.create(gpa, atom, .c2n);
            if (bonded_nitrogens.items.len == 3) return try Group.create(gpa, atom, .cg);
        }
        var n_co2: usize = 0;
        for (atom.bonded_atoms.items) |b| {
            if (b.isElement("O") and std.mem.indexOf(u8, b.sybyl_type, "O.co2") != null) n_co2 += 1;
        }
        if (n_co2 == 2) return try Group.create(gpa, atom, .oco);
    }
    if (eql(u8, st, "F")) return try Group.create(gpa, atom, .f);
    if (eql(u8, st, "Cl")) return try Group.create(gpa, atom, .cl);
    if (eql(u8, st, "O.3")) {
        if (atom.countBondedHeavyAtoms() == 1) {
            if (atom.countBondedElements("P") == 1) return try Group.create(gpa, atom, .op);
            return try Group.create(gpa, atom, .oh);
        } else {
            return try Group.create(gpa, atom, .o3);
        }
    }
    if (eql(u8, st, "O.2")) return try Group.create(gpa, atom, .o2);
    if (eql(u8, st, "S.3")) {
        if (atom.countBondedHeavyAtoms() == 1) return try Group.create(gpa, atom, .sh);
    }
    return null;
}
