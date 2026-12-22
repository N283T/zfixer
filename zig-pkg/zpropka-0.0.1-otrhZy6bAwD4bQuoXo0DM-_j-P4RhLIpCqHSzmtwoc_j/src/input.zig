//! Ported from propka/input.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! PDB input: atom lines, conformations (alternate locations and models).

const std = @import("std");
const pm = @import("pymath.zig");
const Allocator = std.mem.Allocator;
const Atom = @import("atom.zig").Atom;
const MolecularContainer = @import("molecular_container.zig").MolecularContainer;
const ConformationContainer = @import("conformation_container.zig").ConformationContainer;
const Parameters = @import("parameters.zig").Parameters;

pub const ConfAtom = struct { conformation: []const u8, atom: *Atom };

/// get_atom_lines_from_pdb: parse ATOM/HETATM records into (conformation,
/// atom) pairs following PROPKA's semantics.
pub fn getAtomLinesFromPdb(
    gpa: Allocator,
    text: []const u8,
    ignore_residues: []const []const u8,
    keep_protons: bool,
    chains: ?[]const []const u8,
) ![]ConfAtom {
    var out: std.ArrayList(ConfAtom) = .empty;
    const next_residue = "\x00next_residue";
    var nterm_residue: []const u8 = next_residue;
    var old_residue: ?[]const u8 = null;
    var terminal: ?[]const u8 = null;
    var model: i64 = 1;
    var lines = std.mem.splitScalar(u8, text, '\n');
    while (lines.next()) |raw| {
        // universal newlines: strip a trailing '\r'
        const line = if (raw.len > 0 and raw[raw.len - 1] == '\r') raw[0 .. raw.len - 1] else raw;
        const tag = pm.slice(line, 0, 6);
        if (std.mem.eql(u8, tag, "MODEL ")) {
            model = try pm.parseInt(pm.slice(line, 6, line.len));
            nterm_residue = next_residue;
        }
        if (std.mem.eql(u8, tag, "TER   ")) nterm_residue = next_residue;
        const is_atom = std.mem.eql(u8, tag, "ATOM  ");
        if (!(is_atom or std.mem.eql(u8, tag, "HETATM"))) continue;
        if (line.len < 22) return error.TruncatedAtomRecord;
        var alt_conf_tag = line[16];
        const residue_name = pm.slice(line, 12, 16);
        const residue_number = pm.slice(line, 22, 26);
        // check if we want this residue
        var ignored = false;
        for (ignore_residues) |r| {
            if (std.mem.eql(u8, pm.slice(line, 17, 20), r)) ignored = true;
        }
        if (ignored) continue;
        if (chains) |cs| {
            var ok = false;
            for (cs) |c| {
                if (std.mem.eql(u8, c, line[21..22])) ok = true;
            }
            if (!ok) continue;
        }
        // set the Nterm residue number
        if (std.mem.eql(u8, nterm_residue, next_residue) and is_atom) {
            const same = if (old_residue) |o| std.mem.eql(u8, o, residue_number) else false;
            if (!same) {
                nterm_residue = residue_number;
                old_residue = null;
            }
        }
        // Identify the configuration; convert digits to letters
        if (alt_conf_tag >= '1' and alt_conf_tag <= '9') alt_conf_tag += 16;
        if (alt_conf_tag == ' ') alt_conf_tag = 'A';
        const conformation = try gpa.print("{d}{c}", .{ model, alt_conf_tag });
        // set the terminal
        if (is_atom) {
            const rn = pm.strip(residue_name);
            if (std.mem.eql(u8, rn, "N") and std.mem.eql(u8, nterm_residue, residue_number)) terminal = "N+";
            if (std.mem.eql(u8, rn, "OXT") or std.mem.eql(u8, rn, "O''")) {
                terminal = "C-";
                nterm_residue = next_residue;
                old_residue = residue_number;
            }
        }
        const atom = try Atom.fromPdbLine(gpa, line);
        atom.terminal = terminal;
        if (!(atom.isElement("H") and !keep_protons)) {
            try out.append(gpa, .{ .conformation = conformation, .atom = atom });
        }
        terminal = null;
    }
    return out.items;
}

fn conformationSorterKey(conf: []const u8) i64 {
    const model = pm.parseInt(conf[0 .. conf.len - 1]) catch 0;
    return model * 100 + @as(i64, conf[conf.len - 1]);
}

/// read_pdb + read_molecule_file (PDB branch): read atoms, top up
/// conformations, set up bonding and protonation, extract groups, sort
/// atoms, and find covalently coupled groups.
pub fn readPdb(mc: *MolecularContainer, text: []const u8, name: []const u8) !void {
    const g = mc.gpa();
    mc.name = try g.dupe(u8, name);
    const params = mc.parameters;
    const lines = try getAtomLinesFromPdb(g, text, params.ignore_residues.items, mc.options.keep_protons, mc.options.chains);
    for (lines) |ca| {
        const gop = try mc.conformations.getOrPut(g, ca.conformation);
        if (!gop.found_existing) gop.value_ptr.* = try ConformationContainer.create(mc, ca.conformation);
        try gop.value_ptr.*.addAtom(ca.atom);
    }
    if (mc.conformations.count() == 0) return error.NoConformations;
    const names = try g.dupe([]const u8, mc.conformations.keys());
    std.sort.block([]const u8, names, {}, struct {
        fn lt(_: void, a: []const u8, b: []const u8) bool {
            return conformationSorterKey(a) < conformationSorterKey(b);
        }
    }.lt);
    try mc.conformation_names.appendSlice(g, names);
    try mc.topUpConformations();
    // protein_precheck only emits warnings in PROPKA.
    try mc.setupBondingAndProtonation();
    try mc.extractGroups();
    for (mc.conformation_names.items) |n| mc.conf(n).sortAtoms();
    try mc.findCovalentlyCoupledGroups();
}

/// Stem of a path (like `pathlib.Path(p).stem`).
pub fn pathStem(path: []const u8) []const u8 {
    const base = std.fs.path.basename(path);
    if (std.mem.lastIndexOfScalar(u8, base, '.')) |i| {
        if (i > 0) return base[0..i];
    }
    return base;
}
