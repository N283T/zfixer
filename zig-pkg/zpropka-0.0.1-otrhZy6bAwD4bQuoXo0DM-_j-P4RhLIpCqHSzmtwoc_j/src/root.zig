//! zpropka: a Zig port of PROPKA 3.5.1 (protein pKa prediction).
//!
//! This is a derivative work of PROPKA (https://github.com/jensengroup/propka),
//! licensed under the GNU Lesser General Public License v2.1. See LICENSE and
//! NOTICE.md.

const std = @import("std");

pub const propka_version = "3.5.1";

pub const pymath = @import("pymath.zig");
pub const vector_algebra = @import("vector_algebra.zig");
pub const calculations = @import("calculations.zig");
pub const parameters = @import("parameters.zig");
pub const atom = @import("atom.zig");
pub const bonds = @import("bonds.zig");
pub const protonate = @import("protonate.zig");
pub const ligand = @import("ligand.zig");
pub const determinant = @import("determinant.zig");
pub const group = @import("group.zig");
pub const energy = @import("energy.zig");
pub const determinants = @import("determinants.zig");
pub const iterative = @import("iterative.zig");
pub const coupled_groups = @import("coupled_groups.zig");
pub const conformation_container = @import("conformation_container.zig");
pub const molecular_container = @import("molecular_container.zig");
pub const input = @import("input.zig");
pub const output = @import("output.zig");
pub const json_output = @import("json_output.zig");
pub const lib = @import("lib.zig");
pub const api = @import("api.zig");

pub const Parameters = parameters.Parameters;
pub const Options = lib.Options;
pub const MolecularContainer = molecular_container.MolecularContainer;

/// Run the full PROPKA pipeline on PDB text. `name` is used as the molecule
/// name (PROPKA uses the input file stem). The caller owns the returned
/// container and must call `deinit` on it.
pub fn runPdb(gpa: std.mem.Allocator, params: *const Parameters, pdb_text: []const u8, name: []const u8, options: Options) !*MolecularContainer {
    const mc = try MolecularContainer.create(gpa, params, options);
    errdefer mc.deinit();
    try input.readPdb(mc, pdb_text, name);
    try mc.calculatePka();
    return mc;
}

test {
    std.testing.refAllDecls(@This());
}
