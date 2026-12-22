//! Ported from propka/output.py (PROPKA 3.5.1, LGPL-2.1).
//!
//! Writes the PROPKA `.pka` result file. Number formatting reproduces
//! Python's `str.format` (correctly rounded, half-even) and the folding
//! profile reproduces PROPKA's `decimal.Decimal` based pH filtering.

const std = @import("std");
const pm = @import("pymath.zig");
const Writer = std.Io.Writer;
const MolecularContainer = @import("molecular_container.zig").MolecularContainer;
const Parameters = @import("parameters.zig").Parameters;

pub const version = "3.5.1";

pub const Date = struct { year: i64, month: u8, day: u8 };

pub fn writePropkaHeader(w: *Writer, date: Date) !void {
    // f"propka{__version__:<53} {today!s:>43}\n"
    try w.writeAll("propka");
    try pm.padRight(w, version, 53);
    try w.writeByte(' ');
    var buf: [32]u8 = undefined;
    const ds = try std.fmt.bufPrint(&buf, "{d:0>4}-{d:0>2}-{d:0>2}", .{ @as(u64, @intCast(date.year)), date.month, date.day });
    try pm.padLeft(w, ds, 43);
    try w.writeAll("\n");
    try w.writeAll(
        \\
        \\-------------------------------------------------------------------------------
        \\--                                                                           --
        \\--  PROPKA: A PROTEIN PKA PREDICTOR                                          --
        \\--                                                                           --
        \\--  VERSION 1.0,  04/25/2004,  IOWA CITY                                     --
        \\--  BY HUI LI                                                                --
        \\--                                                                           --
        \\--  VERSION 2.0,  11/05/2007, IOWA CITY/COPENHAGEN                           --
        \\--  BY DELPHINE C. BAS AND DAVID M. ROGERS                                   --
        \\--                                                                           --
        \\--  VERSION 3.0,  01/06/2011, COPENHAGEN                                     --
        \\--  BY MATS H.M. OLSSON AND CHRESTEN R. SONDERGARD                           --
        \\--                                                                           --
        \\--  VERSION 3.1,  07/01/2011, COPENHAGEN                                     --
        \\--  BY CHRESTEN R. SONDERGARD AND MATS H.M. OLSSON                           --
        \\--                                                                           --
        \\--  VERSION 3.2,  06/17/2020, PLANET EARTH                                   --
        \\--  SEE ABOVE FOR AUTHORS                                                    --
        \\--                                                                           --
        \\-------------------------------------------------------------------------------
        \\
    );
}

pub fn writeReferencesHeader(w: *Writer) !void {
    try w.writeAll(
        \\
        \\-------------------------------------------------------------------------------
        \\References:
        \\
        \\Very Fast Empirical Prediction and Rationalization of Protein pKa Values.
        \\Hui Li, Andrew D. Robertson and Jan H. Jensen. PROTEINS: Structure, Function,
        \\and Bioinformatics. 61:704-721 (2005)
        \\
        \\Very Fast Prediction and Rationalization of pKa Values for Protein-Ligand
        \\Complexes.  Delphine C. Bas, David M. Rogers and Jan H. Jensen.  PROTEINS:
        \\Structure, Function, and Bioinformatics 73:765-783 (2008)
        \\
        \\PROPKA3: Consistent Treatment of Internal and Surface Residues in Empirical
        \\pKa predictions.  Mats H.M. Olsson, Chresten R. Sondergard, Michal Rostkowski,
        \\and Jan H. Jensen.  Journal of Chemical Theory and Computation, 7(2):525-537
        \\(2011)
        \\
        \\Improved Treatment of Ligands and Coupling Effects in Empirical Calculation
        \\and Rationalization of pKa Values.  Chresten R. Sondergaard, Mats H.M. Olsson,
        \\Michal Rostkowski, and Jan H. Jensen.  Journal of Chemical Theory and
        \\Computation, (2011)
        \\-------------------------------------------------------------------------------
        \\
    );
}

fn writeTheLine(w: *Writer) !void {
    try w.splatByteAll('-', 104);
}

pub fn writeDeterminantSection(w: *Writer, mc: *MolecularContainer, conformation: []const u8) !void {
    const params = mc.parameters;
    try w.writeAll(
        \\
        \\---------  -----   ------   ---------------------    --------------    --------------    --------------
        \\                            DESOLVATION  EFFECTS       SIDECHAIN          BACKBONE        COULOMBIC
        \\ RESIDUE    pKa    BURIED     REGULAR      RE        HYDROGEN BOND     HYDROGEN BOND      INTERACTION
        \\---------  -----   ------   ---------   ---------    --------------    --------------    --------------
        \\
    );
    try w.writeByte('\n');
    const c = mc.conf(conformation);
    const remove = params.remove_penalised_group != 0;
    for (c.chains.items) |chain| {
        for (params.write_out_order.items) |rt| {
            for (c.groups.items) |g| {
                if (!std.mem.eql(u8, g.atom.chain_id, chain)) continue;
                if (std.mem.eql(u8, g.residue_type, rt)) try g.writeDeterminantString(w, remove);
            }
        }
    }
    if (c.non_covalently_coupled_groups and !mc.options.display_coupled_residues) {
        try w.writeAll("Coupled residues (marked *) were detected.");
        try w.writeAll("Please rerun PropKa with the --display-coupled-residues \n");
        try w.writeAll("or -d option for detailed information.\n");
    }
}

pub fn writeSummarySection(w: *Writer, mc: *MolecularContainer, conformation: []const u8) !void {
    const params = mc.parameters;
    try writeTheLine(w);
    try w.writeAll("\nSUMMARY OF THIS PREDICTION\n");
    try w.writeAll("       Group      pKa  model-pKa   ligand atom-type\n");
    const c = mc.conf(conformation);
    const remove = params.remove_penalised_group != 0;
    for (params.write_out_order.items) |rt| {
        for (c.groups.items) |g| {
            if (std.mem.eql(u8, g.residue_type, rt)) try g.writeSummaryString(w, remove);
        }
    }
}

/// Exact decimal helpers emulating `round(Decimal(x), n)` (ROUND_HALF_EVEN)
/// as an integer count of 10^-n units.
fn decimalRound(x: f64, n: u32) i128 {
    const v: f128 = @as(f128, x);
    var p: f128 = 1.0;
    for (0..n) |_| p *= 10.0;
    const m = @abs(v * p);
    const fl = @floor(m);
    const d = m - fl;
    var r = fl;
    if (d > 0.5) {
        r = fl + 1.0;
    } else if (d == 0.5) {
        const half = fl / 2.0;
        if (@floor(half) != half) r = fl + 1.0;
    }
    const k: i128 = @intFromFloat(r);
    return if (v < 0) -k else k;
}

/// Compare an exact decimal k*10^-n with a float: returns order of
/// (k*10^-n) relative to f.
fn decCmpFloat(k: i128, n: u32, f: f64) std.math.Order {
    var p: f128 = 1.0;
    for (0..n) |_| p *= 10.0;
    const lhs: f128 = @floatFromInt(k);
    const rhs: f128 = @as(f128, f) * p; // exact
    return std.math.order(lhs, rhs);
}

fn writeDecimal(w: *Writer, k: i128, n: u32, width: usize, prec: u32) !void {
    // Format the exact decimal k*10^-n with `prec` places (half-even).
    std.debug.assert(prec <= n);
    var div: i128 = 1;
    for (0..(n - prec)) |_| div *= 10;
    const neg = k < 0;
    const ak: i128 = if (neg) -k else k;
    var q = @divTrunc(ak, div);
    const r = @rem(ak, div);
    if (div > 1) {
        const twice = 2 * r;
        if (twice > div or (twice == div and @rem(q, 2) == 1)) q += 1;
    }
    var p: i128 = 1;
    for (0..prec) |_| p *= 10;
    var buf: [64]u8 = undefined;
    const s = try std.fmt.bufPrint(&buf, "{s}{d}.{d:0>[3]}", .{ if (neg) "-" else "", @as(u128, @intCast(@divTrunc(q, p))), @as(u128, @intCast(@rem(q, p))), prec });
    try pm.padLeft(w, s, width);
}

pub fn writeFoldingProfileSection(w: *Writer, mc: *MolecularContainer, conformation: []const u8, reference: []const u8, window: [3]f64) !void {
    try writeTheLine(w);
    try w.writeAll("\n");
    try w.writeAll("Free energy of   folding (kcal/mol) as a function");
    try w.print(" of pH (using {s} reference)\n", .{reference});
    const fp = try mc.getFoldingProfile(conformation, reference, mc.options.grid);
    // delta = round(Decimal(window[2]), 2)
    const delta = decimalRound(window[2], 2); // units of 0.01
    for (fp.profile) |p| {
        const ph = decimalRound(p[0], 3); // units of 0.001
        if (decCmpFloat(ph, 3, window[0]) != .lt and decCmpFloat(ph, 3, window[1]) != .gt) {
            // ph % delta (Decimal remainder, sign of dividend)
            const delta_milli = delta * 10;
            const rem = if (delta_milli != 0) @rem(ph, delta_milli) else ph;
            if (decCmpFloat(rem, 3, 0.05) == .lt or decCmpFloat(rem, 3, 0.95) == .gt) {
                try writeDecimal(w, ph, 3, 6, 2);
                try pm.writeFixed(w, p[1], 10, 2);
                try w.writeByte('\n');
            }
        }
    }
    try w.writeAll("\n");
    if (fp.opt.ph) |ph_opt| {
        try w.writeAll("The pH of optimum stability is ");
        try pm.writeFixed(w, ph_opt, 4, 1);
        try w.writeAll(" for which the free energy is ");
        try pm.writeFixed(w, fp.opt.dg, 6, 1);
        try w.writeAll(" kcal/mol at 298K\n");
    } else {
        try w.writeAll("Could not determine pH optimum\n");
    }
    if (fp.range_80pct) |r| {
        try w.writeAll("The free energy is within 80 % of maximum");
        try w.writeAll(" at pH ");
        try pm.writeFixed(w, r[0], 4, 1);
        try w.writeAll(" to ");
        try pm.writeFixed(w, r[1], 4, 1);
        try w.writeAll("\n");
    } else {
        try w.writeAll("Could not determine pH values where the free energy");
        try w.writeAll(" is within 80 % of minimum\n");
    }
    if (fp.stability_range) |r| {
        try w.writeAll("The free energy is negative in the range");
        try w.writeAll(" ");
        try pm.writeFixed(w, r[0], 4, 1);
        try w.writeAll(" - ");
        try pm.writeFixed(w, r[1], 4, 1);
        try w.writeAll("\n\n");
    } else {
        try w.writeAll("Could not determine the pH-range where the free");
        try w.writeAll(" energy is negative\n\n");
    }
}

pub fn writeChargeProfileSection(w: *Writer, mc: *MolecularContainer, conformation: []const u8) !void {
    try w.writeAll("Protein charge of folded and unfolded state as a function of pH\n");
    const profile = try mc.getChargeProfile(conformation, mc.options.grid);
    try w.writeAll("    pH  unfolded  folded\n");
    for (profile) |p| {
        try pm.writeFixed(w, p[0], 6, 2);
        try pm.writeFixed(w, p[1], 10, 2);
        try pm.writeFixed(w, p[2], 8, 2);
        try w.writeByte('\n');
    }
    const pi = mc.getPi(conformation);
    try w.writeAll("The pI is ");
    try pm.writeFixed(w, pi[0], 5, 2);
    try w.writeAll(" (folded) and ");
    try pm.writeFixed(w, pi[1], 5, 2);
    try w.writeAll(" (unfolded)\n");
}

/// write_pka: the complete `.pka` file for conformation `AVR`.
pub fn writePka(w: *Writer, mc: *MolecularContainer, date: Date) !void {
    const conformation = "AVR";
    try writePropkaHeader(w, date);
    try w.writeAll("\n");
    try writeReferencesHeader(w);
    try w.writeAll("\n");
    // get_warning_header() is empty
    try w.writeAll("\n");
    try writeDeterminantSection(w, mc, conformation);
    try writeSummarySection(w, mc, conformation);
    try writeTheLine(w);
    try w.writeAll("\n");
    try writeFoldingProfileSection(w, mc, conformation, mc.options.reference, mc.options.window);
    try writeChargeProfileSection(w, mc, conformation);
}
