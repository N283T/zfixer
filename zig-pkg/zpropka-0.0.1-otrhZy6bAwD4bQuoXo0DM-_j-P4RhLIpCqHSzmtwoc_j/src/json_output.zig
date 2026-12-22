//! zpropka extension (not part of PROPKA 3.5.1; LGPL-2.1 as part of this
//! derivative work): JSON export of the conformation-averaged results.
//!
//! One entry per group listed in the PROPKA summary section, in the same
//! order, with the model pKa, predicted pKa and the determinant breakdown
//! (desolvation, side-chain hydrogen bonds, backbone hydrogen bonds and
//! Coulomb interactions).

const std = @import("std");
const Writer = std.Io.Writer;
const MolecularContainer = @import("molecular_container.zig").MolecularContainer;
const group_mod = @import("group.zig");
const Group = group_mod.Group;

fn writeString(w: *Writer, s: []const u8) !void {
    try std.json.Stringify.encodeJsonString(s, .{}, w);
}

fn writeNumber(w: *Writer, x: f64) !void {
    if (!std.math.isFinite(x)) {
        try w.writeAll("null");
        return;
    }
    try w.print("{d}", .{x});
}

fn writeDeterminants(w: *Writer, g: *Group, t: group_mod.DetType) !void {
    var total: f64 = 0.0;
    for (g.dets(t).items) |d| total += d.value;
    try w.writeAll("{\"total\": ");
    try writeNumber(w, total);
    try w.writeAll(", \"contributions\": [");
    for (g.dets(t).items, 0..) |d, i| {
        if (i > 0) try w.writeAll(", ");
        try w.writeAll("{\"group\": ");
        try writeString(w, d.label);
        try w.writeAll(", \"value\": ");
        try writeNumber(w, d.value);
        try w.writeAll("}");
    }
    try w.writeAll("]}");
}

pub fn writeJson(w: *Writer, mc: *MolecularContainer, input_name: []const u8) !void {
    const params = mc.parameters;
    const c = mc.conf("AVR");
    const remove = params.remove_penalised_group != 0;
    try w.writeAll("{\n  \"program\": \"zpropka\",\n  \"propka_version\": \"3.5.1\",\n  \"input\": ");
    try writeString(w, input_name);
    const pi = mc.getPi("AVR");
    try w.writeAll(",\n  \"pI\": {\"folded\": ");
    try writeNumber(w, pi[0]);
    try w.writeAll(", \"unfolded\": ");
    try writeNumber(w, pi[1]);
    try w.writeAll("},\n  \"groups\": [");
    var first = true;
    for (params.write_out_order.items) |rt| {
        for (c.groups.items) |g| {
            if (!std.mem.eql(u8, g.residue_type, rt)) continue;
            if (g.coupled_titrating_group != null and remove) continue;
            try w.writeAll(if (first) "\n    {" else ",\n    {");
            first = false;
            try w.writeAll("\"label\": ");
            try writeString(w, g.label);
            try w.writeAll(", \"residue_type\": ");
            try writeString(w, g.residue_type);
            try w.writeAll(", \"group_type\": ");
            try writeString(w, g.type);
            try w.writeAll(", \"res_name\": ");
            try writeString(w, std.mem.trim(u8, g.atom.res_name, " "));
            try w.writeAll(", \"res_num\": ");
            try w.print("{d}", .{g.atom.res_num});
            try w.writeAll(", \"chain\": ");
            try writeString(w, g.atom.chain_id);
            try w.writeAll(", \"atom\": ");
            try writeString(w, g.atom.name);
            try w.writeAll(", \"ligand\": ");
            try w.writeAll(if (g.atom.type == .hetatm) "true" else "false");
            try w.writeAll(",\n     \"pka\": ");
            try writeNumber(w, g.pka_value);
            try w.writeAll(", \"model_pka\": ");
            try writeNumber(w, g.model_pka);
            try w.writeAll(", \"buried\": ");
            try writeNumber(w, g.buried);
            try w.writeAll(", \"coupled\": ");
            try w.writeAll(if (g.non_covalently_coupled_groups.items.len > 0) "true" else "false");
            try w.writeAll(",\n     \"desolvation\": {\"regular\": ");
            try writeNumber(w, g.energy_volume);
            try w.writeAll(", \"num_volume\": ");
            try writeNumber(w, g.num_volume);
            try w.writeAll(", \"re\": ");
            try writeNumber(w, g.energy_local);
            try w.writeAll(", \"num_local\": ");
            try writeNumber(w, g.num_local);
            try w.writeAll("},\n     \"sidechain_hbond\": ");
            try writeDeterminants(w, g, .sidechain);
            try w.writeAll(",\n     \"backbone_hbond\": ");
            try writeDeterminants(w, g, .backbone);
            try w.writeAll(",\n     \"coulomb\": ");
            try writeDeterminants(w, g, .coulomb);
            try w.writeAll("}");
        }
    }
    try w.writeAll("\n  ]\n}\n");
}
