//! zpropka extension (not part of PROPKA 3.5.1; LGPL-2.1 as part of this
//! derivative work): a small, stable library API.
//!
//! `predictPdb` runs the full PROPKA pipeline on PDB text and returns a flat,
//! owned list of per-group results in PROPKA summary order. Callers do not
//! need to know the internal container/group types, so the internals can
//! follow upstream PROPKA without breaking dependants such as zreduce.

const std = @import("std");
const Allocator = std.mem.Allocator;
const parameters = @import("parameters.zig");
const lib = @import("lib.zig");
const input = @import("input.zig");
const molecular_container = @import("molecular_container.zig");
const group_mod = @import("group.zig");

pub const engine_name = "zpropka";
pub const propka_version = "3.5.1";

pub const GroupResult = struct {
    /// PROPKA residue type: "ASP", "GLU", "HIS", "CYS", "TYR", "LYS", "ARG",
    /// "N+", "C-", or a ligand group type.
    residue_type: []const u8,
    res_name: []const u8,
    chain_id: []const u8,
    res_num: i64,
    /// Insertion code ("" or one character).
    icode: []const u8,
    ligand: bool,
    pka: f64,
    model_pka: f64,
    /// Buried fraction (0–1) as computed by PROPKA.
    buried: f64,
    /// Desolvation shift (regular volume term + local "re" term).
    desolvation: f64,
    sidechain_hbond: f64,
    backbone_hbond: f64,
    coulomb: f64,
    coupled: bool,
};

pub const Prediction = struct {
    arena: std.heap.ArenaAllocator,
    groups: []GroupResult,
    pi_folded: f64,
    pi_unfolded: f64,

    pub fn deinit(self: *Prediction) void {
        self.arena.deinit();
    }
};

fn sumDets(g: *group_mod.Group, t: group_mod.DetType) f64 {
    var total: f64 = 0.0;
    for (g.dets(t).items) |d| total += d.value;
    return total;
}

/// Run PROPKA with its default parameters on PDB text.
pub fn predictPdb(gpa: Allocator, pdb_text: []const u8, name: []const u8, options: lib.Options) !Prediction {
    var params = try parameters.Parameters.loadDefault(gpa);
    defer params.deinit();
    return predictPdbWithParameters(gpa, &params, pdb_text, name, options);
}

pub fn predictPdbWithParameters(
    gpa: Allocator,
    params: *const parameters.Parameters,
    pdb_text: []const u8,
    name: []const u8,
    options: lib.Options,
) !Prediction {
    const mc = try molecular_container.MolecularContainer.create(gpa, params, options);
    defer mc.deinit();
    try input.readPdb(mc, pdb_text, name);
    try mc.calculatePka();

    var arena = std.heap.ArenaAllocator.init(gpa);
    errdefer arena.deinit();
    const a = arena.allocator();
    var list: std.ArrayListUnmanaged(GroupResult) = .empty;

    const c = mc.conf("AVR");
    const remove = params.remove_penalised_group != 0;
    for (params.write_out_order.items) |rt| {
        for (c.groups.items) |g| {
            if (!std.mem.eql(u8, g.residue_type, rt)) continue;
            if (g.coupled_titrating_group != null and remove) continue;
            try list.append(a, .{
                .residue_type = try a.dupe(u8, g.residue_type),
                .res_name = try a.dupe(u8, std.mem.trim(u8, g.atom.res_name, " ")),
                .chain_id = try a.dupe(u8, g.atom.chain_id),
                .res_num = g.atom.res_num,
                .icode = try a.dupe(u8, std.mem.trim(u8, g.atom.icode, " ")),
                .ligand = g.atom.type == .hetatm,
                .pka = g.pka_value,
                .model_pka = g.model_pka,
                .buried = g.buried,
                .desolvation = g.energy_volume + g.energy_local,
                .sidechain_hbond = sumDets(g, .sidechain),
                .backbone_hbond = sumDets(g, .backbone),
                .coulomb = sumDets(g, .coulomb),
                .coupled = g.non_covalently_coupled_groups.items.len > 0,
            });
        }
    }
    const pi = mc.getPi("AVR");
    return .{ .arena = arena, .groups = try list.toOwnedSlice(a), .pi_folded = pi[0], .pi_unfolded = pi[1] };
}
