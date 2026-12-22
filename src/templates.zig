//! Standard 20 amino acid + 8 DNA/RNA heavy-atom ideal templates,
//! 126 OpenMM PDBFixer nonstandard-residue substitutions, and water/buffer classification.

const std = @import("std");

pub const TemplateAtom = struct {
    name: []const u8,
    element: u8, // atomic number (6=C, 7=N, 8=O, 15=P, 16=S)
    pos: [3]f64,
};

pub const ResidueTemplate = struct {
    comp_id: []const u8,
    code1: u8,
    is_protein: bool,
    is_nucleic: bool,
    atoms: []const TemplateAtom,
    /// Optional chi1 bond (anchor0 -> anchor1) for clash-avoiding rotamer sweep; atoms after index `chi1_start` rotate.
    chi1_a: ?[]const u8 = null,
    chi1_b: ?[]const u8 = null,
    chi1_start: usize = 0,
};

const atoms_ALA = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ -0.966, 0.493, 1.500 } },
    .{ .name = "CA", .element = 6, .pos = .{ 0.257, 0.418, 0.692 } },
    .{ .name = "C", .element = 6, .pos = .{ -0.094, 0.017, -0.716 } },
    .{ .name = "O", .element = 8, .pos = .{ -1.056, -0.682, -0.923 } },
    .{ .name = "CB", .element = 6, .pos = .{ 1.204, -0.620, 1.296 } },
};
const atoms_CYS = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ 1.585, 0.483, -0.081 } },
    .{ .name = "CA", .element = 6, .pos = .{ 0.141, 0.450, 0.186 } },
    .{ .name = "C", .element = 6, .pos = .{ -0.095, 0.006, 1.606 } },
    .{ .name = "O", .element = 8, .pos = .{ 0.685, -0.742, 2.143 } },
    .{ .name = "CB", .element = 6, .pos = .{ -0.533, -0.530, -0.774 } },
    .{ .name = "SG", .element = 16, .pos = .{ -0.247, 0.004, -2.484 } },
};
const atoms_ASP = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ -0.317, 1.688, 0.066 } },
    .{ .name = "CA", .element = 6, .pos = .{ -0.470, 0.286, -0.344 } },
    .{ .name = "C", .element = 6, .pos = .{ -1.868, -0.180, -0.029 } },
    .{ .name = "O", .element = 8, .pos = .{ -2.534, 0.415, 0.786 } },
    .{ .name = "CB", .element = 6, .pos = .{ 0.539, -0.580, 0.413 } },
    .{ .name = "CG", .element = 6, .pos = .{ 1.938, -0.195, 0.004 } },
    .{ .name = "OD1", .element = 8, .pos = .{ 2.109, 0.681, -0.810 } },
    .{ .name = "OD2", .element = 8, .pos = .{ 2.992, -0.826, 0.543 } },
};
const atoms_GLU = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ 1.199, 1.867, -0.117 } },
    .{ .name = "CA", .element = 6, .pos = .{ 1.138, 0.515, 0.453 } },
    .{ .name = "C", .element = 6, .pos = .{ 2.364, -0.260, 0.041 } },
    .{ .name = "O", .element = 8, .pos = .{ 3.010, 0.096, -0.916 } },
    .{ .name = "CB", .element = 6, .pos = .{ -0.113, -0.200, -0.062 } },
    .{ .name = "CG", .element = 6, .pos = .{ -1.360, 0.517, 0.461 } },
    .{ .name = "CD", .element = 6, .pos = .{ -2.593, -0.187, -0.046 } },
    .{ .name = "OE1", .element = 8, .pos = .{ -2.485, -1.161, -0.753 } },
    .{ .name = "OE2", .element = 8, .pos = .{ -3.811, 0.269, 0.287 } },
};
const atoms_PHE = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ 1.317, 0.962, 1.014 } },
    .{ .name = "CA", .element = 6, .pos = .{ -0.020, 0.426, 1.300 } },
    .{ .name = "C", .element = 6, .pos = .{ -0.109, 0.047, 2.756 } },
    .{ .name = "O", .element = 8, .pos = .{ 0.879, -0.317, 3.346 } },
    .{ .name = "CB", .element = 6, .pos = .{ -0.270, -0.809, 0.434 } },
    .{ .name = "CG", .element = 6, .pos = .{ -0.181, -0.430, -1.020 } },
    .{ .name = "CD1", .element = 6, .pos = .{ 1.031, -0.498, -1.680 } },
    .{ .name = "CD2", .element = 6, .pos = .{ -1.314, -0.018, -1.698 } },
    .{ .name = "CE1", .element = 6, .pos = .{ 1.112, -0.150, -3.015 } },
    .{ .name = "CE2", .element = 6, .pos = .{ -1.231, 0.333, -3.032 } },
    .{ .name = "CZ", .element = 6, .pos = .{ -0.018, 0.265, -3.691 } },
};
const atoms_GLY = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ 1.931, 0.090, -0.034 } },
    .{ .name = "CA", .element = 6, .pos = .{ 0.761, -0.799, -0.008 } },
    .{ .name = "C", .element = 6, .pos = .{ -0.498, 0.029, -0.005 } },
    .{ .name = "O", .element = 8, .pos = .{ -0.429, 1.235, -0.023 } },
};
const atoms_HIS = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ -0.040, -1.210, 0.053 } },
    .{ .name = "CA", .element = 6, .pos = .{ 1.172, -1.709, 0.652 } },
    .{ .name = "C", .element = 6, .pos = .{ 1.083, -3.207, 0.905 } },
    .{ .name = "O", .element = 8, .pos = .{ 0.040, -3.770, 1.222 } },
    .{ .name = "CB", .element = 6, .pos = .{ 1.484, -0.975, 1.962 } },
    .{ .name = "CG", .element = 6, .pos = .{ 2.940, -1.060, 2.353 } },
    .{ .name = "ND1", .element = 7, .pos = .{ 3.380, -2.075, 3.129 } },
    .{ .name = "CD2", .element = 6, .pos = .{ 3.960, -0.251, 2.046 } },
    .{ .name = "CE1", .element = 6, .pos = .{ 4.693, -1.908, 3.317 } },
    .{ .name = "NE2", .element = 7, .pos = .{ 5.058, -0.801, 2.662 } },
};
const atoms_ILE = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ -1.944, 0.335, -0.343 } },
    .{ .name = "CA", .element = 6, .pos = .{ -0.487, 0.519, -0.369 } },
    .{ .name = "C", .element = 6, .pos = .{ 0.066, -0.032, -1.657 } },
    .{ .name = "O", .element = 8, .pos = .{ -0.484, -0.958, -2.203 } },
    .{ .name = "CB", .element = 6, .pos = .{ 0.140, -0.219, 0.814 } },
    .{ .name = "CG1", .element = 6, .pos = .{ -0.421, 0.341, 2.122 } },
    .{ .name = "CG2", .element = 6, .pos = .{ 1.658, -0.027, 0.788 } },
    .{ .name = "CD1", .element = 6, .pos = .{ 0.206, -0.397, 3.305 } },
};
const atoms_LYS = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ 1.422, 1.796, 0.198 } },
    .{ .name = "CA", .element = 6, .pos = .{ 1.394, 0.355, 0.484 } },
    .{ .name = "C", .element = 6, .pos = .{ 2.657, -0.284, -0.032 } },
    .{ .name = "O", .element = 8, .pos = .{ 3.316, 0.275, -0.876 } },
    .{ .name = "CB", .element = 6, .pos = .{ 0.184, -0.278, -0.206 } },
    .{ .name = "CG", .element = 6, .pos = .{ -1.102, 0.282, 0.407 } },
    .{ .name = "CD", .element = 6, .pos = .{ -2.313, -0.351, -0.283 } },
    .{ .name = "CE", .element = 6, .pos = .{ -3.598, 0.208, 0.329 } },
    .{ .name = "NZ", .element = 7, .pos = .{ -4.761, -0.400, -0.332 } },
};
const atoms_LEU = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ -1.661, 0.627, -0.406 } },
    .{ .name = "CA", .element = 6, .pos = .{ -0.205, 0.441, -0.467 } },
    .{ .name = "C", .element = 6, .pos = .{ 0.180, -0.055, -1.836 } },
    .{ .name = "O", .element = 8, .pos = .{ -0.591, -0.731, -2.474 } },
    .{ .name = "CB", .element = 6, .pos = .{ 0.221, -0.583, 0.585 } },
    .{ .name = "CG", .element = 6, .pos = .{ -0.170, -0.079, 1.976 } },
    .{ .name = "CD1", .element = 6, .pos = .{ 0.256, -1.104, 3.029 } },
    .{ .name = "CD2", .element = 6, .pos = .{ 0.526, 1.254, 2.250 } },
};
const atoms_MET = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ -1.816, 0.142, -1.166 } },
    .{ .name = "CA", .element = 6, .pos = .{ -0.392, 0.499, -1.214 } },
    .{ .name = "C", .element = 6, .pos = .{ 0.206, 0.002, -2.504 } },
    .{ .name = "O", .element = 8, .pos = .{ -0.236, -0.989, -3.033 } },
    .{ .name = "CB", .element = 6, .pos = .{ 0.334, -0.145, -0.032 } },
    .{ .name = "CG", .element = 6, .pos = .{ -0.273, 0.359, 1.277 } },
    .{ .name = "SD", .element = 16, .pos = .{ 0.589, -0.405, 2.678 } },
    .{ .name = "CE", .element = 6, .pos = .{ -0.314, 0.353, 4.056 } },
};
const atoms_ASN = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ -0.293, 1.686, 0.094 } },
    .{ .name = "CA", .element = 6, .pos = .{ -0.448, 0.292, -0.340 } },
    .{ .name = "C", .element = 6, .pos = .{ -1.846, -0.179, -0.031 } },
    .{ .name = "O", .element = 8, .pos = .{ -2.510, 0.402, 0.794 } },
    .{ .name = "CB", .element = 6, .pos = .{ 0.562, -0.588, 0.401 } },
    .{ .name = "CG", .element = 6, .pos = .{ 1.960, -0.197, -0.002 } },
    .{ .name = "OD1", .element = 8, .pos = .{ 2.132, 0.697, -0.804 } },
    .{ .name = "ND2", .element = 7, .pos = .{ 3.019, -0.841, 0.527 } },
};
const atoms_PRO = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ -0.816, 1.108, 0.254 } },
    .{ .name = "CA", .element = 6, .pos = .{ 0.001, -0.107, 0.509 } },
    .{ .name = "C", .element = 6, .pos = .{ 1.408, 0.091, 0.005 } },
    .{ .name = "O", .element = 8, .pos = .{ 1.650, 0.980, -0.777 } },
    .{ .name = "CB", .element = 6, .pos = .{ -0.703, -1.227, -0.286 } },
    .{ .name = "CG", .element = 6, .pos = .{ -2.163, -0.753, -0.439 } },
    .{ .name = "CD", .element = 6, .pos = .{ -2.218, 0.614, 0.276 } },
};
const atoms_GLN = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ 1.858, -0.148, 1.125 } },
    .{ .name = "CA", .element = 6, .pos = .{ 0.517, 0.451, 1.112 } },
    .{ .name = "C", .element = 6, .pos = .{ -0.236, 0.022, 2.344 } },
    .{ .name = "O", .element = 8, .pos = .{ -0.005, -1.049, 2.851 } },
    .{ .name = "CB", .element = 6, .pos = .{ -0.236, -0.013, -0.135 } },
    .{ .name = "CG", .element = 6, .pos = .{ 0.529, 0.421, -1.385 } },
    .{ .name = "CD", .element = 6, .pos = .{ -0.213, -0.036, -2.614 } },
    .{ .name = "OE1", .element = 8, .pos = .{ -1.252, -0.650, -2.500 } },
    .{ .name = "NE2", .element = 7, .pos = .{ 0.277, 0.236, -3.839 } },
};
const atoms_ARG = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ -0.469, 1.110, -0.993 } },
    .{ .name = "CA", .element = 6, .pos = .{ 0.004, 2.294, -1.708 } },
    .{ .name = "C", .element = 6, .pos = .{ -0.907, 2.521, -2.901 } },
    .{ .name = "O", .element = 8, .pos = .{ -1.827, 1.789, -3.242 } },
    .{ .name = "CB", .element = 6, .pos = .{ 1.475, 2.150, -2.127 } },
    .{ .name = "CG", .element = 6, .pos = .{ 1.745, 1.017, -3.130 } },
    .{ .name = "CD", .element = 6, .pos = .{ 3.210, 0.954, -3.557 } },
    .{ .name = "NE", .element = 7, .pos = .{ 4.071, 0.726, -2.421 } },
    .{ .name = "CZ", .element = 6, .pos = .{ 5.469, 0.624, -2.528 } },
    .{ .name = "NH1", .element = 7, .pos = .{ 6.259, 0.404, -1.405 } },
    .{ .name = "NH2", .element = 7, .pos = .{ 6.078, 0.744, -3.773 } },
};
const atoms_SER = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ 1.525, 0.493, -0.608 } },
    .{ .name = "CA", .element = 6, .pos = .{ 0.100, 0.469, -0.252 } },
    .{ .name = "C", .element = 6, .pos = .{ -0.053, 0.004, 1.173 } },
    .{ .name = "O", .element = 8, .pos = .{ 0.751, -0.760, 1.649 } },
    .{ .name = "CB", .element = 6, .pos = .{ -0.642, -0.489, -1.184 } },
    .{ .name = "OG", .element = 8, .pos = .{ -0.496, -0.049, -2.535 } },
};
const atoms_THR = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ 1.543, -0.702, 0.430 } },
    .{ .name = "CA", .element = 6, .pos = .{ 0.122, -0.706, 0.056 } },
    .{ .name = "C", .element = 6, .pos = .{ -0.038, -0.090, -1.309 } },
    .{ .name = "O", .element = 8, .pos = .{ 0.732, 0.761, -1.683 } },
    .{ .name = "CB", .element = 6, .pos = .{ -0.675, 0.104, 1.079 } },
    .{ .name = "OG1", .element = 8, .pos = .{ -0.193, 1.448, 1.103 } },
    .{ .name = "CG2", .element = 6, .pos = .{ -0.511, -0.521, 2.466 } },
};
const atoms_VAL = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ 1.564, -0.642, 0.454 } },
    .{ .name = "CA", .element = 6, .pos = .{ 0.145, -0.698, 0.079 } },
    .{ .name = "C", .element = 6, .pos = .{ -0.037, -0.093, -1.288 } },
    .{ .name = "O", .element = 8, .pos = .{ 0.703, 0.784, -1.664 } },
    .{ .name = "CB", .element = 6, .pos = .{ -0.682, 0.086, 1.098 } },
    .{ .name = "CG1", .element = 6, .pos = .{ -0.497, -0.528, 2.487 } },
    .{ .name = "CG2", .element = 6, .pos = .{ -0.218, 1.543, 1.119 } },
};
const atoms_TRP = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ 1.278, 1.121, 2.059 } },
    .{ .name = "CA", .element = 6, .pos = .{ -0.008, 0.417, 1.970 } },
    .{ .name = "C", .element = 6, .pos = .{ -0.490, 0.076, 3.357 } },
    .{ .name = "O", .element = 8, .pos = .{ 0.308, -0.130, 4.240 } },
    .{ .name = "CB", .element = 6, .pos = .{ 0.168, -0.868, 1.161 } },
    .{ .name = "CG", .element = 6, .pos = .{ 0.650, -0.526, -0.225 } },
    .{ .name = "CD1", .element = 6, .pos = .{ 1.928, -0.418, -0.622 } },
    .{ .name = "CD2", .element = 6, .pos = .{ -0.186, -0.256, -1.396 } },
    .{ .name = "NE1", .element = 7, .pos = .{ 1.978, -0.095, -1.951 } },
    .{ .name = "CE2", .element = 6, .pos = .{ 0.701, 0.014, -2.454 } },
    .{ .name = "CE3", .element = 6, .pos = .{ -1.564, -0.210, -1.615 } },
    .{ .name = "CZ2", .element = 6, .pos = .{ 0.190, 0.314, -3.712 } },
    .{ .name = "CZ3", .element = 6, .pos = .{ -2.044, 0.086, -2.859 } },
    .{ .name = "CH2", .element = 6, .pos = .{ -1.173, 0.348, -3.907 } },
};
const atoms_TYR = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ 1.320, 0.952, 1.428 } },
    .{ .name = "CA", .element = 6, .pos = .{ -0.018, 0.429, 1.734 } },
    .{ .name = "C", .element = 6, .pos = .{ -0.103, 0.094, 3.201 } },
    .{ .name = "O", .element = 8, .pos = .{ 0.886, -0.254, 3.799 } },
    .{ .name = "CB", .element = 6, .pos = .{ -0.274, -0.831, 0.907 } },
    .{ .name = "CG", .element = 6, .pos = .{ -0.189, -0.496, -0.559 } },
    .{ .name = "CD1", .element = 6, .pos = .{ 1.022, -0.589, -1.219 } },
    .{ .name = "CD2", .element = 6, .pos = .{ -1.324, -0.102, -1.244 } },
    .{ .name = "CE1", .element = 6, .pos = .{ 1.103, -0.282, -2.563 } },
    .{ .name = "CE2", .element = 6, .pos = .{ -1.247, 0.210, -2.587 } },
    .{ .name = "CZ", .element = 6, .pos = .{ -0.032, 0.118, -3.252 } },
    .{ .name = "OH", .element = 8, .pos = .{ 0.044, 0.420, -4.574 } },
};

const atoms_A = [_]TemplateAtom{
    .{ .name = "P", .element = 15, .pos = .{ 1.157, -0.191, -5.449 } },
    .{ .name = "OP1", .element = 8, .pos = .{ 1.766, 1.136, -5.214 } },
    .{ .name = "OP2", .element = 8, .pos = .{ -0.050, -0.049, -6.504 } },
    .{ .name = "O5'", .element = 8, .pos = .{ 0.589, -0.774, -4.060 } },
    .{ .name = "C5'", .element = 6, .pos = .{ -0.387, 0.155, -3.589 } },
    .{ .name = "C4'", .element = 6, .pos = .{ -0.968, -0.341, -2.264 } },
    .{ .name = "O4'", .element = 8, .pos = .{ 0.069, -0.437, -1.264 } },
    .{ .name = "C3'", .element = 6, .pos = .{ -1.972, 0.685, -1.695 } },
    .{ .name = "O3'", .element = 8, .pos = .{ -3.312, 0.306, -2.013 } },
    .{ .name = "C2'", .element = 6, .pos = .{ -1.741, 0.630, -0.168 } },
    .{ .name = "O2'", .element = 8, .pos = .{ -2.932, 0.217, 0.505 } },
    .{ .name = "C1'", .element = 6, .pos = .{ -0.622, -0.421, 0.003 } },
    .{ .name = "N9", .element = 7, .pos = .{ 0.291, -0.025, 1.077 } },
    .{ .name = "C8", .element = 6, .pos = .{ 1.398, 0.759, 0.946 } },
    .{ .name = "N7", .element = 7, .pos = .{ 1.976, 0.909, 2.102 } },
    .{ .name = "C5", .element = 6, .pos = .{ 1.276, 0.238, 3.047 } },
    .{ .name = "C6", .element = 6, .pos = .{ 1.423, 0.037, 4.430 } },
    .{ .name = "N6", .element = 7, .pos = .{ 2.477, 0.610, 5.120 } },
    .{ .name = "N1", .element = 7, .pos = .{ 0.524, -0.710, 5.061 } },
    .{ .name = "C2", .element = 6, .pos = .{ -0.484, -1.260, 4.410 } },
    .{ .name = "N3", .element = 7, .pos = .{ -0.659, -1.105, 3.115 } },
    .{ .name = "C4", .element = 6, .pos = .{ 0.189, -0.374, 2.400 } },
};
const atoms_G = [_]TemplateAtom{
    .{ .name = "P", .element = 15, .pos = .{ -1.010, -0.360, 5.697 } },
    .{ .name = "OP1", .element = 8, .pos = .{ -1.697, 0.939, 5.533 } },
    .{ .name = "OP2", .element = 8, .pos = .{ 0.226, -0.188, 6.714 } },
    .{ .name = "O5'", .element = 8, .pos = .{ -0.464, -0.863, 4.269 } },
    .{ .name = "C5'", .element = 6, .pos = .{ 0.443, 0.134, 3.798 } },
    .{ .name = "C4'", .element = 6, .pos = .{ 1.001, -0.283, 2.437 } },
    .{ .name = "O4'", .element = 8, .pos = .{ -0.066, -0.401, 1.471 } },
    .{ .name = "C3'", .element = 6, .pos = .{ 1.926, 0.815, 1.871 } },
    .{ .name = "O3'", .element = 8, .pos = .{ 3.296, 0.499, 2.128 } },
    .{ .name = "C2'", .element = 6, .pos = .{ 1.642, 0.801, 0.351 } },
    .{ .name = "O2'", .element = 8, .pos = .{ 2.828, 0.477, -0.377 } },
    .{ .name = "C1'", .element = 6, .pos = .{ 0.576, -0.303, 0.182 } },
    .{ .name = "N9", .element = 7, .pos = .{ -0.396, 0.079, -0.845 } },
    .{ .name = "C8", .element = 6, .pos = .{ -1.539, 0.797, -0.645 } },
    .{ .name = "N7", .element = 7, .pos = .{ -2.165, 0.954, -1.775 } },
    .{ .name = "C5", .element = 6, .pos = .{ -1.463, 0.348, -2.764 } },
    .{ .name = "C6", .element = 6, .pos = .{ -1.655, 0.196, -4.157 } },
    .{ .name = "O6", .element = 8, .pos = .{ -2.633, 0.672, -4.708 } },
    .{ .name = "N1", .element = 7, .pos = .{ -0.725, -0.484, -4.862 } },
    .{ .name = "C2", .element = 6, .pos = .{ 0.360, -1.017, -4.234 } },
    .{ .name = "N2", .element = 7, .pos = .{ 1.285, -1.709, -4.975 } },
    .{ .name = "N3", .element = 7, .pos = .{ 0.550, -0.883, -2.941 } },
    .{ .name = "C4", .element = 6, .pos = .{ -0.325, -0.217, -2.179 } },
};
const atoms_C = [_]TemplateAtom{
    .{ .name = "P", .element = 15, .pos = .{ 1.201, -0.079, -4.673 } },
    .{ .name = "OP1", .element = 8, .pos = .{ 1.844, 1.197, -4.291 } },
    .{ .name = "OP2", .element = 8, .pos = .{ 0.036, 0.206, -5.747 } },
    .{ .name = "O5'", .element = 8, .pos = .{ 0.567, -0.773, -3.366 } },
    .{ .name = "C5'", .element = 6, .pos = .{ -0.394, 0.141, -2.838 } },
    .{ .name = "C4'", .element = 6, .pos = .{ -1.037, -0.459, -1.587 } },
    .{ .name = "O4'", .element = 8, .pos = .{ -0.038, -0.688, -0.569 } },
    .{ .name = "C3'", .element = 6, .pos = .{ -2.026, 0.543, -0.952 } },
    .{ .name = "O3'", .element = 8, .pos = .{ -3.366, 0.243, -1.348 } },
    .{ .name = "C2'", .element = 6, .pos = .{ -1.849, 0.333, 0.570 } },
    .{ .name = "O2'", .element = 8, .pos = .{ -3.076, -0.099, 1.161 } },
    .{ .name = "C1'", .element = 6, .pos = .{ -0.772, -0.769, 0.672 } },
    .{ .name = "N1", .element = 7, .pos = .{ 0.116, -0.510, 1.808 } },
    .{ .name = "C2", .element = 6, .pos = .{ 0.804, 0.643, 1.869 } },
    .{ .name = "O2", .element = 8, .pos = .{ 0.681, 1.464, 0.975 } },
    .{ .name = "N3", .element = 7, .pos = .{ 1.619, 0.905, 2.890 } },
    .{ .name = "C4", .element = 6, .pos = .{ 1.772, 0.030, 3.875 } },
    .{ .name = "N4", .element = 7, .pos = .{ 2.616, 0.310, 4.924 } },
    .{ .name = "C5", .element = 6, .pos = .{ 1.068, -1.191, 3.838 } },
    .{ .name = "C6", .element = 6, .pos = .{ 0.239, -1.439, 2.797 } },
};
const atoms_U = [_]TemplateAtom{
    .{ .name = "P", .element = 15, .pos = .{ -1.183, 0.084, -4.675 } },
    .{ .name = "OP1", .element = 8, .pos = .{ -1.832, -1.191, -4.298 } },
    .{ .name = "OP2", .element = 8, .pos = .{ -0.015, -0.204, -5.745 } },
    .{ .name = "O5'", .element = 8, .pos = .{ -0.552, 0.773, -3.364 } },
    .{ .name = "C5'", .element = 6, .pos = .{ 0.404, -0.145, -2.834 } },
    .{ .name = "C4'", .element = 6, .pos = .{ 1.044, 0.452, -1.580 } },
    .{ .name = "O4'", .element = 8, .pos = .{ 0.041, 0.682, -0.564 } },
    .{ .name = "C3'", .element = 6, .pos = .{ 2.028, -0.551, -0.939 } },
    .{ .name = "O3'", .element = 8, .pos = .{ 3.371, -0.251, -1.324 } },
    .{ .name = "C2'", .element = 6, .pos = .{ 1.842, -0.346, 0.580 } },
    .{ .name = "O2'", .element = 8, .pos = .{ 3.066, 0.083, 1.181 } },
    .{ .name = "C1'", .element = 6, .pos = .{ 0.769, 0.760, 0.681 } },
    .{ .name = "N1", .element = 7, .pos = .{ -0.125, 0.501, 1.813 } },
    .{ .name = "C2", .element = 6, .pos = .{ -0.843, -0.634, 1.848 } },
    .{ .name = "O2", .element = 8, .pos = .{ -0.740, -1.437, 0.942 } },
    .{ .name = "N3", .element = 7, .pos = .{ -1.668, -0.899, 2.879 } },
    .{ .name = "C4", .element = 6, .pos = .{ -1.794, -0.018, 3.892 } },
    .{ .name = "O4", .element = 8, .pos = .{ -2.544, -0.255, 4.822 } },
    .{ .name = "C5", .element = 6, .pos = .{ -1.047, 1.183, 3.864 } },
    .{ .name = "C6", .element = 6, .pos = .{ -0.223, 1.421, 2.821 } },
};
const atoms_DA = [_]TemplateAtom{
    .{ .name = "P", .element = 15, .pos = .{ 1.079, -0.219, -5.400 } },
    .{ .name = "OP1", .element = 8, .pos = .{ 1.926, 0.933, -5.019 } },
    .{ .name = "OP2", .element = 8, .pos = .{ -0.059, 0.268, -6.429 } },
    .{ .name = "O5'", .element = 8, .pos = .{ 0.386, -0.834, -4.084 } },
    .{ .name = "C5'", .element = 6, .pos = .{ -0.404, 0.207, -3.508 } },
    .{ .name = "C4'", .element = 6, .pos = .{ -1.094, -0.314, -2.246 } },
    .{ .name = "O4'", .element = 8, .pos = .{ -0.122, -0.627, -1.222 } },
    .{ .name = "C3'", .element = 6, .pos = .{ -1.960, 0.796, -1.599 } },
    .{ .name = "O3'", .element = 8, .pos = .{ -3.264, 0.832, -2.182 } },
    .{ .name = "C2'", .element = 6, .pos = .{ -2.028, 0.335, -0.124 } },
    .{ .name = "C1'", .element = 6, .pos = .{ -0.820, -0.608, 0.033 } },
    .{ .name = "N9", .element = 7, .pos = .{ 0.067, -0.110, 1.088 } },
    .{ .name = "C8", .element = 6, .pos = .{ 1.107, 0.754, 0.925 } },
    .{ .name = "N7", .element = 7, .pos = .{ 1.680, 0.981, 2.071 } },
    .{ .name = "C5", .element = 6, .pos = .{ 1.042, 0.283, 3.041 } },
    .{ .name = "C6", .element = 6, .pos = .{ 1.214, 0.133, 4.427 } },
    .{ .name = "N6", .element = 7, .pos = .{ 2.224, 0.806, 5.092 } },
    .{ .name = "N1", .element = 7, .pos = .{ 0.381, -0.666, 5.086 } },
    .{ .name = "C2", .element = 6, .pos = .{ -0.584, -1.312, 4.460 } },
    .{ .name = "N3", .element = 7, .pos = .{ -0.780, -1.207, 3.163 } },
    .{ .name = "C4", .element = 6, .pos = .{ 0.003, -0.431, 2.420 } },
};
const atoms_DG = [_]TemplateAtom{
    .{ .name = "P", .element = 15, .pos = .{ -0.924, -0.420, 5.658 } },
    .{ .name = "OP1", .element = 8, .pos = .{ -1.880, 0.667, 5.353 } },
    .{ .name = "OP2", .element = 8, .pos = .{ 0.206, 0.125, 6.664 } },
    .{ .name = "O5'", .element = 8, .pos = .{ -0.232, -0.925, 4.295 } },
    .{ .name = "C5'", .element = 6, .pos = .{ 0.444, 0.201, 3.734 } },
    .{ .name = "C4'", .element = 6, .pos = .{ 1.127, -0.212, 2.429 } },
    .{ .name = "O4'", .element = 8, .pos = .{ 0.147, -0.570, 1.428 } },
    .{ .name = "C3'", .element = 6, .pos = .{ 1.870, 0.992, 1.796 } },
    .{ .name = "O3'", .element = 8, .pos = .{ 3.188, 1.119, 2.335 } },
    .{ .name = "C2'", .element = 6, .pos = .{ 1.920, 0.593, 0.302 } },
    .{ .name = "C1'", .element = 6, .pos = .{ 0.791, -0.444, 0.150 } },
    .{ .name = "N9", .element = 7, .pos = .{ -0.174, 0.012, -0.852 } },
    .{ .name = "C8", .element = 6, .pos = .{ -1.278, 0.778, -0.618 } },
    .{ .name = "N7", .element = 7, .pos = .{ -1.910, 0.995, -1.735 } },
    .{ .name = "C5", .element = 6, .pos = .{ -1.251, 0.383, -2.749 } },
    .{ .name = "C6", .element = 6, .pos = .{ -1.467, 0.278, -4.143 } },
    .{ .name = "O6", .element = 8, .pos = .{ -2.427, 0.815, -4.668 } },
    .{ .name = "N1", .element = 7, .pos = .{ -0.579, -0.426, -4.878 } },
    .{ .name = "C2", .element = 6, .pos = .{ 0.487, -1.027, -4.280 } },
    .{ .name = "N2", .element = 7, .pos = .{ 1.368, -1.742, -5.051 } },
    .{ .name = "N3", .element = 7, .pos = .{ 0.698, -0.938, -2.986 } },
    .{ .name = "C4", .element = 6, .pos = .{ -0.133, -0.251, -2.194 } },
};
const atoms_DC = [_]TemplateAtom{
    .{ .name = "P", .element = 15, .pos = .{ 1.158, -0.056, -4.574 } },
    .{ .name = "OP1", .element = 8, .pos = .{ 1.973, 1.060, -4.045 } },
    .{ .name = "OP2", .element = 8, .pos = .{ 0.052, 0.521, -5.590 } },
    .{ .name = "O5'", .element = 8, .pos = .{ 0.426, -0.811, -3.354 } },
    .{ .name = "C5'", .element = 6, .pos = .{ -0.400, 0.157, -2.707 } },
    .{ .name = "C4'", .element = 6, .pos = .{ -1.129, -0.498, -1.532 } },
    .{ .name = "O4'", .element = 8, .pos = .{ -0.192, -0.902, -0.509 } },
    .{ .name = "C3'", .element = 6, .pos = .{ -2.035, 0.530, -0.809 } },
    .{ .name = "O3'", .element = 8, .pos = .{ -3.317, 0.610, -1.436 } },
    .{ .name = "C2'", .element = 6, .pos = .{ -2.151, -0.079, 0.608 } },
    .{ .name = "C1'", .element = 6, .pos = .{ -0.935, -1.020, 0.715 } },
    .{ .name = "N1", .element = 7, .pos = .{ -0.096, -0.623, 1.848 } },
    .{ .name = "C2", .element = 6, .pos = .{ 0.441, 0.609, 1.883 } },
    .{ .name = "O2", .element = 8, .pos = .{ 0.223, 1.385, 0.967 } },
    .{ .name = "N3", .element = 7, .pos = .{ 1.208, 0.996, 2.901 } },
    .{ .name = "C4", .element = 6, .pos = .{ 1.462, 0.173, 3.909 } },
    .{ .name = "N4", .element = 7, .pos = .{ 2.256, 0.583, 4.955 } },
    .{ .name = "C5", .element = 6, .pos = .{ 0.917, -1.127, 3.900 } },
    .{ .name = "C6", .element = 6, .pos = .{ 0.136, -1.504, 2.861 } },
};
const atoms_DT = [_]TemplateAtom{
    .{ .name = "P", .element = 15, .pos = .{ -3.682, 0.104, 1.624 } },
    .{ .name = "OP1", .element = 8, .pos = .{ -4.120, -0.830, 2.714 } },
    .{ .name = "OP2", .element = 8, .pos = .{ -4.615, 1.409, 1.426 } },
    .{ .name = "O5'", .element = 8, .pos = .{ -2.207, 0.741, 1.821 } },
    .{ .name = "C5'", .element = 6, .pos = .{ -1.719, 1.633, 0.833 } },
    .{ .name = "C4'", .element = 6, .pos = .{ -0.325, 2.097, 1.234 } },
    .{ .name = "O4'", .element = 8, .pos = .{ 0.534, 0.940, 1.270 } },
    .{ .name = "C3'", .element = 6, .pos = .{ 0.295, 3.055, 0.226 } },
    .{ .name = "O3'", .element = 8, .pos = .{ 1.252, 3.890, 0.874 } },
    .{ .name = "C2'", .element = 6, .pos = .{ 0.997, 2.129, -0.740 } },
    .{ .name = "C1'", .element = 6, .pos = .{ 1.444, 0.991, 0.163 } },
    .{ .name = "N1", .element = 7, .pos = .{ 1.451, -0.278, -0.505 } },
    .{ .name = "C2", .element = 6, .pos = .{ 2.620, -0.775, -1.120 } },
    .{ .name = "O2", .element = 8, .pos = .{ 3.697, -0.176, -1.131 } },
    .{ .name = "N3", .element = 7, .pos = .{ 2.481, -2.024, -1.734 } },
    .{ .name = "C4", .element = 6, .pos = .{ 1.334, -2.801, -1.794 } },
    .{ .name = "O4", .element = 8, .pos = .{ 1.282, -3.894, -2.351 } },
    .{ .name = "C5", .element = 6, .pos = .{ 0.144, -2.211, -1.125 } },
    .{ .name = "C7", .element = 6, .pos = .{ -1.134, -2.988, -1.147 } },
    .{ .name = "C6", .element = 6, .pos = .{ 0.274, -1.015, -0.536 } },
};

const atoms_ACE = [_]TemplateAtom{
    .{ .name = "CH3", .element = 6, .pos = .{ -1.240, 0.000, 0.000 } },
    .{ .name = "C", .element = 6, .pos = .{ 0.250, 0.000, 0.000 } },
    .{ .name = "O", .element = 8, .pos = .{ 0.870, 1.070, 0.000 } },
};
const atoms_NME = [_]TemplateAtom{
    .{ .name = "N", .element = 7, .pos = .{ 0.000, 0.000, 0.000 } },
    .{ .name = "C", .element = 6, .pos = .{ 1.450, 0.000, 0.000 } },
};
const atoms_I = [_]TemplateAtom{
    .{ .name = "P", .element = 15, .pos = .{ -1.010, -0.360, 5.697 } },
    .{ .name = "OP1", .element = 8, .pos = .{ -1.697, 0.939, 5.533 } },
    .{ .name = "OP2", .element = 8, .pos = .{ 0.226, -0.188, 6.714 } },
    .{ .name = "O5'", .element = 8, .pos = .{ -0.464, -0.863, 4.269 } },
    .{ .name = "C5'", .element = 6, .pos = .{ 0.443, 0.134, 3.798 } },
    .{ .name = "C4'", .element = 6, .pos = .{ 1.001, -0.283, 2.437 } },
    .{ .name = "O4'", .element = 8, .pos = .{ -0.066, -0.401, 1.471 } },
    .{ .name = "C3'", .element = 6, .pos = .{ 1.926, 0.815, 1.871 } },
    .{ .name = "O3'", .element = 8, .pos = .{ 3.296, 0.499, 2.128 } },
    .{ .name = "C2'", .element = 6, .pos = .{ 1.642, 0.801, 0.351 } },
    .{ .name = "O2'", .element = 8, .pos = .{ 2.828, 0.477, -0.377 } },
    .{ .name = "C1'", .element = 6, .pos = .{ 0.576, -0.303, 0.182 } },
    .{ .name = "N9", .element = 7, .pos = .{ -0.396, 0.079, -0.845 } },
    .{ .name = "C8", .element = 6, .pos = .{ -1.539, 0.797, -0.645 } },
    .{ .name = "N7", .element = 7, .pos = .{ -2.165, 0.954, -1.775 } },
    .{ .name = "C5", .element = 6, .pos = .{ -1.463, 0.348, -2.764 } },
    .{ .name = "C6", .element = 6, .pos = .{ -1.655, 0.196, -4.157 } },
    .{ .name = "O6", .element = 8, .pos = .{ -2.633, 0.672, -4.708 } },
    .{ .name = "N1", .element = 7, .pos = .{ -0.725, -0.484, -4.862 } },
    .{ .name = "C2", .element = 6, .pos = .{ 0.360, -1.017, -4.234 } },
    .{ .name = "N3", .element = 7, .pos = .{ 0.550, -0.883, -2.941 } },
    .{ .name = "C4", .element = 6, .pos = .{ -0.325, -0.217, -2.179 } },
};
const atoms_DI = [_]TemplateAtom{
    .{ .name = "P", .element = 15, .pos = .{ -0.924, -0.420, 5.658 } },
    .{ .name = "OP1", .element = 8, .pos = .{ -1.880, 0.667, 5.353 } },
    .{ .name = "OP2", .element = 8, .pos = .{ 0.206, 0.125, 6.664 } },
    .{ .name = "O5'", .element = 8, .pos = .{ -0.232, -0.925, 4.295 } },
    .{ .name = "C5'", .element = 6, .pos = .{ 0.444, 0.201, 3.734 } },
    .{ .name = "C4'", .element = 6, .pos = .{ 1.127, -0.212, 2.429 } },
    .{ .name = "O4'", .element = 8, .pos = .{ 0.147, -0.570, 1.428 } },
    .{ .name = "C3'", .element = 6, .pos = .{ 1.870, 0.992, 1.796 } },
    .{ .name = "O3'", .element = 8, .pos = .{ 3.188, 1.119, 2.335 } },
    .{ .name = "C2'", .element = 6, .pos = .{ 1.920, 0.593, 0.302 } },
    .{ .name = "C1'", .element = 6, .pos = .{ 0.791, -0.444, 0.150 } },
    .{ .name = "N9", .element = 7, .pos = .{ -0.174, 0.012, -0.852 } },
    .{ .name = "C8", .element = 6, .pos = .{ -1.278, 0.778, -0.618 } },
    .{ .name = "N7", .element = 7, .pos = .{ -1.910, 0.995, -1.735 } },
    .{ .name = "C5", .element = 6, .pos = .{ -1.251, 0.383, -2.749 } },
    .{ .name = "C6", .element = 6, .pos = .{ -1.467, 0.278, -4.143 } },
    .{ .name = "O6", .element = 8, .pos = .{ -2.427, 0.815, -4.668 } },
    .{ .name = "N1", .element = 7, .pos = .{ -0.579, -0.426, -4.878 } },
    .{ .name = "C2", .element = 6, .pos = .{ 0.487, -1.027, -4.280 } },
    .{ .name = "N3", .element = 7, .pos = .{ 0.698, -0.938, -2.986 } },
    .{ .name = "C4", .element = 6, .pos = .{ -0.133, -0.251, -2.194 } },
};

pub fn lookupTemplate(comp_id: []const u8) ?*const ResidueTemplate {
    for (&all_templates) |*t| {
        if (std.mem.eql(u8, t.comp_id, comp_id)) return t;
    }
    return null;
}

pub fn lookupByCode1(code1: u8) ?*const ResidueTemplate {
    const up = std.ascii.toUpper(code1);
    for (&all_templates) |*t| {
        if (t.is_protein and t.code1 == up) return t;
    }
    return null;
}

pub const all_templates = [_]ResidueTemplate{
    .{ .comp_id = "ALA", .code1 = 'A', .is_protein = true, .is_nucleic = false, .atoms = &atoms_ALA },
    .{ .comp_id = "CYS", .code1 = 'C', .is_protein = true, .is_nucleic = false, .atoms = &atoms_CYS, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "ASP", .code1 = 'D', .is_protein = true, .is_nucleic = false, .atoms = &atoms_ASP, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "GLU", .code1 = 'E', .is_protein = true, .is_nucleic = false, .atoms = &atoms_GLU, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "PHE", .code1 = 'F', .is_protein = true, .is_nucleic = false, .atoms = &atoms_PHE, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "GLY", .code1 = 'G', .is_protein = true, .is_nucleic = false, .atoms = &atoms_GLY },
    .{ .comp_id = "HIS", .code1 = 'H', .is_protein = true, .is_nucleic = false, .atoms = &atoms_HIS, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "ILE", .code1 = 'I', .is_protein = true, .is_nucleic = false, .atoms = &atoms_ILE, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "LYS", .code1 = 'K', .is_protein = true, .is_nucleic = false, .atoms = &atoms_LYS, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "LEU", .code1 = 'L', .is_protein = true, .is_nucleic = false, .atoms = &atoms_LEU, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "MET", .code1 = 'M', .is_protein = true, .is_nucleic = false, .atoms = &atoms_MET, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "ASN", .code1 = 'N', .is_protein = true, .is_nucleic = false, .atoms = &atoms_ASN, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "PRO", .code1 = 'P', .is_protein = true, .is_nucleic = false, .atoms = &atoms_PRO },
    .{ .comp_id = "GLN", .code1 = 'Q', .is_protein = true, .is_nucleic = false, .atoms = &atoms_GLN, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "ARG", .code1 = 'R', .is_protein = true, .is_nucleic = false, .atoms = &atoms_ARG, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "SER", .code1 = 'S', .is_protein = true, .is_nucleic = false, .atoms = &atoms_SER, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "THR", .code1 = 'T', .is_protein = true, .is_nucleic = false, .atoms = &atoms_THR, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "VAL", .code1 = 'V', .is_protein = true, .is_nucleic = false, .atoms = &atoms_VAL, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "TRP", .code1 = 'W', .is_protein = true, .is_nucleic = false, .atoms = &atoms_TRP, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "TYR", .code1 = 'Y', .is_protein = true, .is_nucleic = false, .atoms = &atoms_TYR, .chi1_a = "CA", .chi1_b = "CB", .chi1_start = 5 },
    .{ .comp_id = "A", .code1 = 'A', .is_protein = false, .is_nucleic = true, .atoms = &atoms_A },
    .{ .comp_id = "G", .code1 = 'G', .is_protein = false, .is_nucleic = true, .atoms = &atoms_G },
    .{ .comp_id = "C", .code1 = 'C', .is_protein = false, .is_nucleic = true, .atoms = &atoms_C },
    .{ .comp_id = "U", .code1 = 'U', .is_protein = false, .is_nucleic = true, .atoms = &atoms_U },
    .{ .comp_id = "DA", .code1 = 'A', .is_protein = false, .is_nucleic = true, .atoms = &atoms_DA },
    .{ .comp_id = "DG", .code1 = 'G', .is_protein = false, .is_nucleic = true, .atoms = &atoms_DG },
    .{ .comp_id = "DC", .code1 = 'C', .is_protein = false, .is_nucleic = true, .atoms = &atoms_DC },
    .{ .comp_id = "DT", .code1 = 'T', .is_protein = false, .is_nucleic = true, .atoms = &atoms_DT },
    .{ .comp_id = "I", .code1 = 'I', .is_protein = false, .is_nucleic = true, .atoms = &atoms_I },
    .{ .comp_id = "DI", .code1 = 'I', .is_protein = false, .is_nucleic = true, .atoms = &atoms_DI },
    .{ .comp_id = "ACE", .code1 = 'X', .is_protein = true, .is_nucleic = false, .atoms = &atoms_ACE },
    .{ .comp_id = "NME", .code1 = 'X', .is_protein = true, .is_nucleic = false, .atoms = &atoms_NME },
};

pub fn isUnknownPolymer(comp_id: []const u8) bool {
    return std.mem.eql(u8, comp_id, "UNK") or std.mem.eql(u8, comp_id, "N") or std.mem.eql(u8, comp_id, "DN");
}

pub fn isWater(comp_id: []const u8) bool {
    return std.mem.eql(u8, comp_id, "HOH") or std.mem.eql(u8, comp_id, "WAT") or
        std.mem.eql(u8, comp_id, "DOD") or std.mem.eql(u8, comp_id, "H2O") or
        std.mem.eql(u8, comp_id, "TIP") or std.mem.eql(u8, comp_id, "TIP3");
}

/// Common crystallization buffers, cryoprotectants, and buffer salts stripped by `--keep-heterogens ligands`.
pub fn isBufferOrSolvent(comp_id: []const u8) bool {
    if (isWater(comp_id)) return true;
    const buffers = [_][]const u8{
        "SO4", "PO4", "GOL", "EDO", "PEG", "PGE", "MPD",   "DMS", "DMSO",
        "ACT", "CIT", "FMT", "TRS", "MES", "EPE", "HEPES", "NO3", "CL",
        "BR",  "IOD", "NA",  "K",   "CS",  "RB",  "NH4",   "BCT", "CO3",
        "1PE", "P6G", "PG4", "2PE", "PE4", "PE8", "BME",   "DTT", "IMD",
    };
    for (buffers) |b| {
        if (std.mem.eql(u8, comp_id, b)) return true;
    }
    return false;
}

const SubEntry = struct { mod: []const u8, std_name: []const u8 };

/// Exact 126-entry OpenMM PDBFixer nonstandard residue substitution table (`pdbfixer.py` lines 66-81)
/// plus common AMBER/CHARMM protonation aliases (`HID`, `HIE`, `HIP`, `CYX`, `CYM`, `ASH`, `GLH`).
pub const nonstandard_substitutions = [_]SubEntry{
    .{ .mod = "2AS", .std_name = "ASP" }, .{ .mod = "3AH", .std_name = "HIS" }, .{ .mod = "5HP", .std_name = "GLU" },
    .{ .mod = "5OW", .std_name = "LYS" }, .{ .mod = "ACL", .std_name = "ARG" }, .{ .mod = "AGM", .std_name = "ARG" },
    .{ .mod = "AIB", .std_name = "ALA" }, .{ .mod = "ALM", .std_name = "ALA" }, .{ .mod = "ALO", .std_name = "THR" },
    .{ .mod = "ALY", .std_name = "LYS" }, .{ .mod = "ARM", .std_name = "ARG" }, .{ .mod = "ASA", .std_name = "ASP" },
    .{ .mod = "ASB", .std_name = "ASP" }, .{ .mod = "ASH", .std_name = "ASP" }, .{ .mod = "ASK", .std_name = "ASP" },
    .{ .mod = "ASL", .std_name = "ASP" }, .{ .mod = "ASQ", .std_name = "ASP" }, .{ .mod = "AYA", .std_name = "ALA" },
    .{ .mod = "BCS", .std_name = "CYS" }, .{ .mod = "BHD", .std_name = "ASP" }, .{ .mod = "BMT", .std_name = "THR" },
    .{ .mod = "BNN", .std_name = "ALA" }, .{ .mod = "BUC", .std_name = "CYS" }, .{ .mod = "BUG", .std_name = "LEU" },
    .{ .mod = "C5C", .std_name = "CYS" }, .{ .mod = "C6C", .std_name = "CYS" }, .{ .mod = "CAS", .std_name = "CYS" },
    .{ .mod = "CCS", .std_name = "CYS" }, .{ .mod = "CEA", .std_name = "CYS" }, .{ .mod = "CGU", .std_name = "GLU" },
    .{ .mod = "CHG", .std_name = "ALA" }, .{ .mod = "CLE", .std_name = "LEU" }, .{ .mod = "CME", .std_name = "CYS" },
    .{ .mod = "CSD", .std_name = "ALA" }, .{ .mod = "CSO", .std_name = "CYS" }, .{ .mod = "CSP", .std_name = "CYS" },
    .{ .mod = "CSS", .std_name = "CYS" }, .{ .mod = "CSW", .std_name = "CYS" }, .{ .mod = "CSX", .std_name = "CYS" },
    .{ .mod = "CXM", .std_name = "MET" }, .{ .mod = "CY1", .std_name = "CYS" }, .{ .mod = "CY3", .std_name = "CYS" },
    .{ .mod = "CYG", .std_name = "CYS" }, .{ .mod = "CYM", .std_name = "CYS" }, .{ .mod = "CYQ", .std_name = "CYS" },
    .{ .mod = "CYX", .std_name = "CYS" }, .{ .mod = "DAH", .std_name = "PHE" }, .{ .mod = "DAL", .std_name = "ALA" },
    .{ .mod = "DAR", .std_name = "ARG" }, .{ .mod = "DAS", .std_name = "ASP" }, .{ .mod = "DCY", .std_name = "CYS" },
    .{ .mod = "DGL", .std_name = "GLU" }, .{ .mod = "DGN", .std_name = "GLN" }, .{ .mod = "DHA", .std_name = "ALA" },
    .{ .mod = "DHI", .std_name = "HIS" }, .{ .mod = "DIL", .std_name = "ILE" }, .{ .mod = "DIV", .std_name = "VAL" },
    .{ .mod = "DLE", .std_name = "LEU" }, .{ .mod = "DLY", .std_name = "LYS" }, .{ .mod = "DNP", .std_name = "ALA" },
    .{ .mod = "DPN", .std_name = "PHE" }, .{ .mod = "DPR", .std_name = "PRO" }, .{ .mod = "DSN", .std_name = "SER" },
    .{ .mod = "DSP", .std_name = "ASP" }, .{ .mod = "DTH", .std_name = "THR" }, .{ .mod = "DTR", .std_name = "TRP" },
    .{ .mod = "DTY", .std_name = "TYR" }, .{ .mod = "DU", .std_name = "DT" },   .{ .mod = "DVA", .std_name = "VAL" },
    .{ .mod = "EFC", .std_name = "CYS" }, .{ .mod = "FLA", .std_name = "ALA" }, .{ .mod = "FME", .std_name = "MET" },
    .{ .mod = "GGL", .std_name = "GLU" }, .{ .mod = "GL3", .std_name = "GLY" }, .{ .mod = "GLH", .std_name = "GLU" },
    .{ .mod = "GLZ", .std_name = "GLY" }, .{ .mod = "GMA", .std_name = "GLU" }, .{ .mod = "GSC", .std_name = "GLY" },
    .{ .mod = "HAC", .std_name = "ALA" }, .{ .mod = "HAR", .std_name = "ARG" }, .{ .mod = "HIC", .std_name = "HIS" },
    .{ .mod = "HID", .std_name = "HIS" }, .{ .mod = "HIE", .std_name = "HIS" }, .{ .mod = "HIP", .std_name = "HIS" },
    .{ .mod = "HMR", .std_name = "ARG" }, .{ .mod = "HPQ", .std_name = "PHE" }, .{ .mod = "HTR", .std_name = "TRP" },
    .{ .mod = "HYP", .std_name = "PRO" }, .{ .mod = "IAS", .std_name = "ASP" }, .{ .mod = "IIL", .std_name = "ILE" },
    .{ .mod = "IYR", .std_name = "TYR" }, .{ .mod = "KCX", .std_name = "LYS" }, .{ .mod = "LLP", .std_name = "LYS" },
    .{ .mod = "LLY", .std_name = "LYS" }, .{ .mod = "LTR", .std_name = "TRP" }, .{ .mod = "LYM", .std_name = "LYS" },
    .{ .mod = "LYZ", .std_name = "LYS" }, .{ .mod = "MAA", .std_name = "ALA" }, .{ .mod = "MEN", .std_name = "ASN" },
    .{ .mod = "MHS", .std_name = "HIS" }, .{ .mod = "MIS", .std_name = "SER" }, .{ .mod = "MK8", .std_name = "LEU" },
    .{ .mod = "MLE", .std_name = "LEU" }, .{ .mod = "MLY", .std_name = "LYS" }, .{ .mod = "MPQ", .std_name = "GLY" },
    .{ .mod = "MSA", .std_name = "GLY" }, .{ .mod = "MSE", .std_name = "MET" }, .{ .mod = "MVA", .std_name = "VAL" },
    .{ .mod = "NEM", .std_name = "HIS" }, .{ .mod = "NEP", .std_name = "HIS" }, .{ .mod = "NLE", .std_name = "LEU" },
    .{ .mod = "NLN", .std_name = "LEU" }, .{ .mod = "NLP", .std_name = "LEU" }, .{ .mod = "NMC", .std_name = "GLY" },
    .{ .mod = "OAS", .std_name = "SER" }, .{ .mod = "OCS", .std_name = "CYS" }, .{ .mod = "OMT", .std_name = "MET" },
    .{ .mod = "PAQ", .std_name = "TYR" }, .{ .mod = "PCA", .std_name = "GLU" }, .{ .mod = "PEC", .std_name = "CYS" },
    .{ .mod = "PHI", .std_name = "PHE" }, .{ .mod = "PHL", .std_name = "PHE" }, .{ .mod = "PR3", .std_name = "CYS" },
    .{ .mod = "PRR", .std_name = "ALA" }, .{ .mod = "PTR", .std_name = "TYR" }, .{ .mod = "PYX", .std_name = "CYS" },
    .{ .mod = "SAC", .std_name = "SER" }, .{ .mod = "SAR", .std_name = "GLY" }, .{ .mod = "SCH", .std_name = "CYS" },
    .{ .mod = "SCS", .std_name = "CYS" }, .{ .mod = "SCY", .std_name = "CYS" }, .{ .mod = "SEL", .std_name = "SER" },
    .{ .mod = "SEP", .std_name = "SER" }, .{ .mod = "SET", .std_name = "SER" }, .{ .mod = "SHC", .std_name = "CYS" },
    .{ .mod = "SHR", .std_name = "LYS" }, .{ .mod = "SMC", .std_name = "CYS" }, .{ .mod = "SOC", .std_name = "CYS" },
    .{ .mod = "STY", .std_name = "TYR" }, .{ .mod = "SVA", .std_name = "SER" }, .{ .mod = "TIH", .std_name = "ALA" },
    .{ .mod = "TPL", .std_name = "TRP" }, .{ .mod = "TPO", .std_name = "THR" }, .{ .mod = "TPQ", .std_name = "ALA" },
    .{ .mod = "TRG", .std_name = "LYS" }, .{ .mod = "TRO", .std_name = "TRP" }, .{ .mod = "TYB", .std_name = "TYR" },
    .{ .mod = "TYI", .std_name = "TYR" }, .{ .mod = "TYQ", .std_name = "TYR" }, .{ .mod = "TYS", .std_name = "TYR" },
    .{ .mod = "TYY", .std_name = "TYR" },
};

pub fn lookupSubstitution(comp_id: []const u8) ?[]const u8 {
    for (&nonstandard_substitutions) |e| {
        if (std.mem.eql(u8, e.mod, comp_id)) return e.std_name;
    }
    return null;
}

test "templates lookup and nonstandard substitutions" {
    try std.testing.expect(lookupTemplate("ALA") != null);
    try std.testing.expectEqual(@as(usize, 14), lookupTemplate("TRP").?.atoms.len);
    try std.testing.expect(lookupTemplate("DA") != null);
    try std.testing.expectEqualStrings("MET", lookupSubstitution("MSE").?);
    try std.testing.expectEqualStrings("SER", lookupSubstitution("SEP").?);
    try std.testing.expectEqualStrings("THR", lookupSubstitution("TPO").?);
    try std.testing.expectEqualStrings("TYR", lookupSubstitution("PTR").?);
    try std.testing.expect(isWater("HOH"));
    try std.testing.expect(isBufferOrSolvent("SO4"));
}
