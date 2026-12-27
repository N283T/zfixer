const std = @import("std");
const build_options = @import("build_options");
const zfixer = @import("zfixer");
const zhyd = @import("zhyd");

const usage_text =
    \\zfixer {s} — Pure-Zig PDBFixer powered by zhyd + zchem (zero Python / OpenMM / RDKit)
    \\
    \\USAGE:
    \\  zfixer <input.pdb|input.cif|input.pdb.gz|input.cif.gz> -o <output.pdb|output.cif> [OPTIONS]
    \\  zfixer --batch <dir|list.txt|list.csv> --out-dir <out_dir> [OPTIONS]
    \\
    \\OPTIONS:
    \\  -o, --out PATH              Output repaired structure (.cif, .pdb, or GROMACS .gro; default: fixed.cif)
    \\      --batch PATH            Batch input (directory, .txt/.csv/.tsv manifest, or file; repeatable)
    \\      --out-dir DIR           Output directory for batch mode (default: fixed_out)
    \\      --out-format FMT        Output format for batch mode: cif (default), pdb, or gro
    \\      --no-write              Batch audit/validate-only mode (do not write repaired structures)
    \\  -r, --recursive             Recursively scan subdirectories in batch mode
    \\  -j, --threads N             Worker threads for batch mode (default: auto CPU count; 1 for zfold)
    \\      --limit N               Process at most N files in batch mode
    \\      --skip-existing         Skip files whose output already exists in --out-dir (alias: --resume)
    \\      --fail-fast             Stop batch workers immediately on first error
    \\      --summary-csv PATH      Write per-structure batch metrics CSV (default: <out-dir>/summary.csv)
    \\      --model N               Model number to extract from multi-model files (default: 1)
    \\      --keep-chains A,B       Keep only the specified comma-separated chain IDs
    \\      --remove-chains C,D     Remove the specified comma-separated chain IDs
    \\      --keep-heterogens MODE  Heterogen policy: all (default), water, ligands, or none
    \\      --no-replace-nonstd     Skip replacing nonstandard residues (MSE->MET, SEP->SER, etc.)
    \\      --mutate SPEC           Point mutation `CHAIN:RESNUM:NEW3` (e.g. A:42:VAL, repeatable)
    \\      --no-missing-residues   Skip rebuilding missing loops from SEQRES / _entity_poly_seq
    \\      --include-terminal-loops Also build missing N/C-terminal tails (default: internal loops only)
    \\      --max-loop-len N        Maximum missing loop length to build (default: 30)
    \\      --loop-engine ENGINE    Loop builder: geometric (CPU, default) or zfold (PATCHR++ diffusion)
    \\      --zfold-bin PATH        Path to zfold executable for --loop-engine zfold (auto-detected)
    \\      --zfold-model NAME      zfold model for neural loop inpainting (default: boltz2)
    \\      --zfold-quant MODE      zfold weight quantization: none, bf16 (default), q8, q4
    \\      --zfold-device MODE     zfold compute device: auto (default), metal, cuda, or cpu
    \\      --zfold-threads N       zfold CPU worker threads (when --zfold-device cpu)
    \\      --zfold-steps N         Override zfold diffusion steps during neural loop inpainting
    \\      --no-missing-atoms      Skip rebuilding missing heavy atoms & terminal OXT
    \\      --no-oxt                Skip adding missing C-terminal OXT atoms
    \\      --no-hydrogens          Skip adding hydrogens via zhyd
    \\      --ccd PATH              CCD dictionary (.zccd, .cif, or .cif.gz) for ligand H placement
    \\      --ph FLOAT              Target pH for pKa-driven protonation states (default: 7.0)
    \\      --no-pka                Use static canonical protonation states instead of pKa prediction
    \\      --no-opt                Skip zhyd H-bond rotator / Asn-Gln-His flip optimization
    \\      --no-flip               Skip Asn/Gln/His 180-deg flip optimization (keep OH/SH/NH3+ opt)
    \\      --water-h               Also place hydrogens on retained water molecules
    \\      --add-solvent           Solvate in periodic TIP3P water box + charge-neutralizing ions
    \\      --box-padding FLOAT     Solvent box padding around solute in Angstroms (default: 10.0)
    \\      --ionic-strength FLOAT  Physiological salt concentration in mol/L (default: 0.15)
    \\      --pos-ion NAME          Positive counter-ion: NA (default), K, LI
    \\      --neg-ion NAME          Negative counter-ion: CL (default), BR, I
    \\      --validate-poses        Run pure-Zig PoseBusters validation on retained HETATM ligands
    \\      --json PATH             Write detailed repair & validation summary as JSON
    \\  -q, --quiet                 Suppress progress output
    \\  -h, --help                  Show help
    \\  -V, --version               Show version
    \\
;

fn fail(comptime fmt: []const u8, args: anytype) noreturn {
    std.debug.print("Error: " ++ fmt ++ "\n", args);
    std.process.exit(2);
}

fn elapsedMs(t0: std.Io.Timestamp, t1: std.Io.Timestamp) f64 {
    return @as(f64, @floatFromInt(t0.durationTo(t1).nanoseconds)) / 1e6;
}

pub fn main(init: std.process.Init) !void {
    const arena = init.arena.allocator();
    const gpa = init.gpa;
    const io = init.io;
    const args = try init.minimal.args.toSlice(arena);
    if (args.len < 2) {
        std.debug.print(usage_text, .{build_options.version});
        return;
    }

    var positional_inputs: std.ArrayListUnmanaged([]const u8) = .empty;
    var batch_inputs: std.ArrayListUnmanaged([]const u8) = .empty;
    var batch_mode = false;
    var out_path: []const u8 = "fixed.cif";
    var out_dir: []const u8 = "fixed_out";
    var out_format: zfixer.batch.OutFormat = .cif;
    var write_outputs = true;
    var recursive = false;
    var skip_existing = false;
    var fail_fast = false;
    var limit: ?usize = null;
    var n_threads: u32 = 0;
    var summary_csv: ?[]const u8 = null;
    var json_path: ?[]const u8 = null;
    var cfg = zfixer.fixer.FixConfig{};
    var keep_chains_list: std.ArrayListUnmanaged([]const u8) = .empty;
    var remove_chains_list: std.ArrayListUnmanaged([]const u8) = .empty;
    var mut_list: std.ArrayListUnmanaged(zfixer.fixer.MutationSpec) = .empty;

    var i: usize = 1;
    while (i < args.len) : (i += 1) {
        const a = args[i];
        const nextVal = struct {
            fn get(list: []const []const u8, idx: *usize, flag: []const u8) []const u8 {
                idx.* += 1;
                if (idx.* >= list.len) fail("{s} requires a value", .{flag});
                return list[idx.*];
            }
        }.get;

        if (std.mem.eql(u8, a, "-h") or std.mem.eql(u8, a, "--help")) {
            std.debug.print(usage_text, .{build_options.version});
            return;
        } else if (std.mem.eql(u8, a, "-V") or std.mem.eql(u8, a, "--version")) {
            std.debug.print("zfixer {s} (propka={any})\n", .{ build_options.version, build_options.propka });
            return;
        } else if (std.mem.eql(u8, a, "-o") or std.mem.eql(u8, a, "--out")) {
            out_path = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--batch")) {
            batch_mode = true;
            try batch_inputs.append(arena, nextVal(args, &i, a));
        } else if (std.mem.eql(u8, a, "--out-dir")) {
            out_dir = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--out-format")) {
            const v = nextVal(args, &i, a);
            if (std.ascii.eqlIgnoreCase(v, "cif") or std.ascii.eqlIgnoreCase(v, "mmcif")) {
                out_format = .cif;
            } else if (std.ascii.eqlIgnoreCase(v, "pdb")) {
                out_format = .pdb;
            } else if (std.ascii.eqlIgnoreCase(v, "gro")) {
                out_format = .gro;
            } else fail("invalid --out-format '{s}' (want cif, pdb, or gro)", .{v});
        } else if (std.mem.eql(u8, a, "--no-write") or std.mem.eql(u8, a, "--validate-only")) {
            write_outputs = false;
        } else if (std.mem.eql(u8, a, "-r") or std.mem.eql(u8, a, "--recursive")) {
            recursive = true;
        } else if (std.mem.eql(u8, a, "-j") or std.mem.eql(u8, a, "--threads")) {
            const v = nextVal(args, &i, a);
            n_threads = std.fmt.parseInt(u32, v, 10) catch fail("invalid --threads '{s}'", .{v});
        } else if (std.mem.eql(u8, a, "--limit")) {
            const v = nextVal(args, &i, a);
            limit = std.fmt.parseInt(usize, v, 10) catch fail("invalid --limit '{s}'", .{v});
        } else if (std.mem.eql(u8, a, "--skip-existing") or std.mem.eql(u8, a, "--resume")) {
            skip_existing = true;
        } else if (std.mem.eql(u8, a, "--fail-fast")) {
            fail_fast = true;
        } else if (std.mem.eql(u8, a, "--summary-csv")) {
            summary_csv = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--model")) {
            const v = nextVal(args, &i, a);
            cfg.model_num = std.fmt.parseInt(u32, v, 10) catch fail("invalid --model '{s}'", .{v});
        } else if (std.mem.eql(u8, a, "--keep-chains")) {
            var it = std.mem.splitScalar(u8, nextVal(args, &i, a), ',');
            while (it.next()) |c| {
                const t = std.mem.trim(u8, c, " ");
                if (t.len > 0) try keep_chains_list.append(arena, t);
            }
        } else if (std.mem.eql(u8, a, "--remove-chains")) {
            var it = std.mem.splitScalar(u8, nextVal(args, &i, a), ',');
            while (it.next()) |c| {
                const t = std.mem.trim(u8, c, " ");
                if (t.len > 0) try remove_chains_list.append(arena, t);
            }
        } else if (std.mem.eql(u8, a, "--keep-heterogens")) {
            const v = nextVal(args, &i, a);
            if (std.ascii.eqlIgnoreCase(v, "all")) {
                cfg.heterogens = .all;
            } else if (std.ascii.eqlIgnoreCase(v, "water")) {
                cfg.heterogens = .water;
            } else if (std.ascii.eqlIgnoreCase(v, "ligands")) {
                cfg.heterogens = .ligands;
            } else if (std.ascii.eqlIgnoreCase(v, "none")) {
                cfg.heterogens = .none;
            } else fail("invalid --keep-heterogens '{s}' (want all, water, ligands, or none)", .{v});
        } else if (std.mem.eql(u8, a, "--no-replace-nonstd")) {
            cfg.replace_nonstandard = false;
        } else if (std.mem.eql(u8, a, "--mutate")) {
            const v = nextVal(args, &i, a);
            // Accept both CHAIN:RESNUM:NEW3 (e.g. A:42:VAL) and CHAIN:OLD-RESNUM-NEW3 (e.g. A:ALA-42-VAL)
            if (std.mem.indexOfScalar(u8, v, ':')) |c1| {
                const ch = v[0..c1];
                const rest = v[c1 + 1 ..];
                if (std.mem.indexOfScalar(u8, rest, ':')) |c2| {
                    const sq = rest[0..c2];
                    const nw = rest[c2 + 1 ..];
                    const res_num = std.fmt.parseInt(i32, sq, 10) catch fail("invalid residue number in --mutate '{s}'", .{v});
                    try mut_list.append(arena, .{ .chain_id = ch, .res_seq = res_num, .new_comp = nw });
                } else {
                    var dash_it = std.mem.splitScalar(u8, rest, '-');
                    const _old = dash_it.next() orelse fail("invalid --mutate '{s}'", .{v});
                    _ = _old;
                    const sq = dash_it.next() orelse fail("invalid --mutate '{s}' (want CHAIN:RESNUM:NEW3 or CHAIN:OLD-RES-NEW)", .{v});
                    const nw = dash_it.next() orelse fail("invalid --mutate '{s}' (want CHAIN:RESNUM:NEW3 or CHAIN:OLD-RES-NEW)", .{v});
                    const res_num = std.fmt.parseInt(i32, sq, 10) catch fail("invalid residue number in --mutate '{s}'", .{v});
                    try mut_list.append(arena, .{ .chain_id = ch, .res_seq = res_num, .new_comp = nw });
                }
            } else fail("invalid --mutate '{s}' (want CHAIN:RESNUM:NEW3 or CHAIN:OLD-RES-NEW)", .{v});
        } else if (std.mem.eql(u8, a, "--no-missing-residues")) {
            cfg.add_missing_residues = false;
        } else if (std.mem.eql(u8, a, "--include-terminal-loops")) {
            cfg.skip_terminal_loops = false;
        } else if (std.mem.eql(u8, a, "--max-loop-len")) {
            const v = nextVal(args, &i, a);
            cfg.max_loop_len = std.fmt.parseInt(u32, v, 10) catch fail("invalid --max-loop-len '{s}'", .{v});
        } else if (std.mem.eql(u8, a, "--loop-engine")) {
            const v = nextVal(args, &i, a);
            if (std.ascii.eqlIgnoreCase(v, "geometric")) {
                cfg.loop_engine = .geometric;
            } else if (std.ascii.eqlIgnoreCase(v, "zfold")) {
                cfg.loop_engine = .zfold;
            } else fail("invalid --loop-engine '{s}' (want geometric or zfold)", .{v});
        } else if (std.mem.eql(u8, a, "--zfold-bin")) {
            cfg.zfold_bin = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--zfold-model")) {
            cfg.zfold_model = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--zfold-quant")) {
            cfg.zfold_quant = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--zfold-device")) {
            cfg.zfold_device = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--zfold-threads")) {
            const v = nextVal(args, &i, a);
            cfg.zfold_threads = std.fmt.parseInt(u32, v, 10) catch fail("invalid --zfold-threads '{s}'", .{v});
        } else if (std.mem.eql(u8, a, "--zfold-steps")) {
            const v = nextVal(args, &i, a);
            cfg.zfold_steps = std.fmt.parseInt(u32, v, 10) catch fail("invalid --zfold-steps '{s}'", .{v});
        } else if (std.mem.eql(u8, a, "--no-missing-atoms")) {
            cfg.add_missing_atoms = false;
        } else if (std.mem.eql(u8, a, "--no-oxt")) {
            cfg.add_terminal_oxt = false;
        } else if (std.mem.eql(u8, a, "--no-hydrogens")) {
            cfg.add_hydrogens = false;
        } else if (std.mem.eql(u8, a, "--ccd")) {
            cfg.ccd_path = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--ph")) {
            const v = nextVal(args, &i, a);
            cfg.ph = std.fmt.parseFloat(f32, v) catch fail("invalid --ph '{s}'", .{v});
            if (!std.math.isFinite(cfg.ph) or cfg.ph < 0.0 or cfg.ph > 14.0) fail("--ph must be finite in [0, 14]", .{});
        } else if (std.mem.eql(u8, a, "--no-pka")) {
            cfg.use_pka = false;
        } else if (std.mem.eql(u8, a, "--no-opt")) {
            cfg.optimize_hydrogens = false;
        } else if (std.mem.eql(u8, a, "--no-flip")) {
            cfg.flip_asn_gln_his = false;
        } else if (std.mem.eql(u8, a, "--water-h")) {
            cfg.add_water_hydrogens = true;
        } else if (std.mem.eql(u8, a, "--add-solvent")) {
            cfg.add_solvent = true;
        } else if (std.mem.eql(u8, a, "--box-padding")) {
            const v = nextVal(args, &i, a);
            cfg.solvent_cfg.padding = std.fmt.parseFloat(f64, v) catch fail("invalid --box-padding '{s}'", .{v});
            if (!std.math.isFinite(cfg.solvent_cfg.padding) or cfg.solvent_cfg.padding < 0.0) fail("--box-padding must be finite and >= 0", .{});
        } else if (std.mem.eql(u8, a, "--ionic-strength")) {
            const v = nextVal(args, &i, a);
            cfg.solvent_cfg.ionic_strength = std.fmt.parseFloat(f64, v) catch fail("invalid --ionic-strength '{s}'", .{v});
            if (!std.math.isFinite(cfg.solvent_cfg.ionic_strength) or cfg.solvent_cfg.ionic_strength < 0.0) fail("--ionic-strength must be finite and >= 0", .{});
        } else if (std.mem.eql(u8, a, "--pos-ion")) {
            cfg.solvent_cfg.positive_ion = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--neg-ion")) {
            cfg.solvent_cfg.negative_ion = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "--validate-poses")) {
            cfg.validate_poses = true;
        } else if (std.mem.eql(u8, a, "--json")) {
            json_path = nextVal(args, &i, a);
        } else if (std.mem.eql(u8, a, "-q") or std.mem.eql(u8, a, "--quiet")) {
            cfg.quiet = true;
        } else if (!std.mem.startsWith(u8, a, "-")) {
            try positional_inputs.append(arena, a);
        } else {
            fail("unknown option '{s}' (see --help)", .{a});
        }
    }

    cfg.keep_chains = keep_chains_list.items;
    cfg.remove_chains = remove_chains_list.items;
    cfg.mutations = mut_list.items;

    // Auto-enable batch mode if --batch was passed, multiple positional inputs were given,
    // or a single positional input is a directory or manifest file (.txt/.lst/.csv/.tsv).
    if (!batch_mode) {
        if (positional_inputs.items.len > 1) {
            batch_mode = true;
        } else if (positional_inputs.items.len == 1) {
            const p0 = positional_inputs.items[0];
            if (std.Io.Dir.cwd().openDir(io, p0, .{ .iterate = true })) |d_open| {
                var d = d_open;
                d.close(io);
                batch_mode = true;
            } else |_| {
                if (std.ascii.endsWithIgnoreCase(p0, ".txt") or
                    std.ascii.endsWithIgnoreCase(p0, ".lst") or
                    std.ascii.endsWithIgnoreCase(p0, ".list") or
                    std.ascii.endsWithIgnoreCase(p0, ".csv") or
                    std.ascii.endsWithIgnoreCase(p0, ".tsv"))
                {
                    batch_mode = true;
                }
            }
        }
    }

    if (batch_mode) {
        for (positional_inputs.items) |p| try batch_inputs.append(arena, p);
        if (batch_inputs.items.len == 0) fail("batch mode requires at least one input directory, manifest, or file", .{});

        const effective_csv: ?[]const u8 = if (summary_csv) |sc|
            sc
        else if (write_outputs)
            try std.fs.path.join(arena, &.{ out_dir, "summary.csv" })
        else
            null;

        var bsum = zfixer.batch.runBatch(gpa, io, .{
            .inputs = batch_inputs.items,
            .out_dir = out_dir,
            .out_format = out_format,
            .write_outputs = write_outputs,
            .recursive = recursive,
            .skip_existing = skip_existing,
            .fail_fast = fail_fast,
            .limit = limit,
            .n_threads = n_threads,
            .summary_csv = effective_csv,
            .summary_json = json_path,
            .fix_cfg = cfg,
            .quiet = cfg.quiet,
        }) catch |err| fail("batch failed: {s}", .{@errorName(err)});
        defer bsum.deinit();

        if (!cfg.quiet) {
            std.debug.print("zfixer {s} batch: {d} files ({d} ok, {d} skipped, {d} failed) in {d:.1} ms ({d:.1} struct/s, {d} threads)\n", .{
                build_options.version,
                bsum.files.len,
                bsum.n_ok,
                bsum.n_skipped,
                bsum.n_failed,
                bsum.wall_ms,
                bsum.throughputPerSec(),
                bsum.threads_used,
            });
            std.debug.print("  Totals:  {d} atoms | +{d} hydrogens | {d} loops (+{d} res) | +{d} HOH", .{
                bsum.total_atoms,
                bsum.total_hydrogens,
                bsum.total_loops,
                bsum.total_residues_added,
                bsum.total_solvent_waters,
            });
            if (cfg.validate_poses) {
                std.debug.print(" | PoseBusters: {d}/{d} ligands PB-valid", .{
                    bsum.total_pb_valid, bsum.total_ligands,
                });
            }
            std.debug.print("\n", .{});
            if (effective_csv) |cp| std.debug.print("  CSV:     {s}\n", .{cp});
            if (json_path) |jp| std.debug.print("  JSON:    {s}\n", .{jp});
        }
        return;
    }

    if (positional_inputs.items.len == 0) fail("missing input file (see --help)", .{});
    const in_path = positional_inputs.items[0];

    var owned_ccd: ?zhyd.ccd.ComponentDict = null;
    defer if (owned_ccd) |*d| d.deinit();
    var ccd_load_ms: f64 = 0.0;
    if (cfg.ccd_path) |ccd_path| {
        if (cfg.add_hydrogens) {
            const ccd_t0 = std.Io.Clock.awake.now(io);
            owned_ccd = zfixer.fixer.loadCcdDict(gpa, ccd_path) catch |err|
                fail("load CCD '{s}': {s}", .{ ccd_path, @errorName(err) });
            ccd_load_ms = elapsedMs(ccd_t0, std.Io.Clock.awake.now(io));
            cfg.ccd_dict = &owned_ccd.?;
            cfg.ccd_path = null;
        }
    }

    const t0 = std.Io.Clock.awake.now(io);
    const raw = zhyd.run.readFile(gpa, in_path) catch |err|
        fail("read '{s}': {s}", .{ in_path, @errorName(err) });
    defer gpa.free(raw);

    const is_pdb = (zhyd.run.detectFormat(in_path) == .pdb);
    var res = zfixer.fixer.fixBufferWithIo(gpa, io, raw, is_pdb, cfg) catch |err|
        fail("fix '{s}': {s}", .{ in_path, @errorName(err) });
    defer res.model.deinit();
    defer res.report.deinit();

    try zfixer.writer.writeStructure(io, out_path, &res.model, res.report.disulfides, res.report.solvent.box);
    const t1 = std.Io.Clock.awake.now(io);
    const ms = elapsedMs(t0, t1);

    if (!cfg.quiet) {
        const r = res.report;
        std.debug.print("zfixer {s}: {s} -> {s} ({d:.1} ms)\n", .{ build_options.version, in_path, out_path, ms });
        std.debug.print("  Repairs: altlocs=-{d} | nonstd={d} | heterogens=-{d} | mutations={d} | loops={d} (+{d} res, engine={s}) | heavy_atoms=+{d} | OXT=+{d} | SS={d}\n", .{
            r.n_altlocs_removed,
            r.n_nonstandard_replaced,
            r.n_heterogens_removed,
            r.n_mutations_applied,
            r.n_missing_loops_built,
            r.n_missing_residues_added,
            if (r.used_zfold_inpaint) "zfold" else "geometric",
            r.n_missing_heavy_atoms_added,
            r.n_oxt_added,
            r.n_disulfides,
        });
        if (owned_ccd) |*d| {
            std.debug.print("  CCD:     {d} components loaded in {d:.1} ms\n", .{
                d.components.count(), ccd_load_ms,
            });
        }
        std.debug.print("  zhyd:    +{d} hydrogens (pH={d:.1}, pKa={any}, movers_opt={d}) | Output: {d} chains, {d} residues, {d} atoms\n", .{
            r.n_hydrogens_added, cfg.ph, cfg.use_pka, r.n_movers_optimized, r.n_final_chains, r.n_final_residues, r.n_final_atoms,
        });
        if (r.solvent.box.valid) {
            const s = r.solvent;
            const net_q = s.solute_charge + @as(i32, @intCast(s.n_pos_ions)) - @as(i32, @intCast(s.n_neg_ions));
            std.debug.print("  solvent: box={d:.2}x{d:.2}x{d:.2} A | +{d} HOH | +{d} {s}, +{d} {s} | solute_q={d}, net_q={d}\n", .{
                s.box.lx,
                s.box.ly,
                s.box.lz,
                s.n_waters_added,
                s.n_pos_ions,
                cfg.solvent_cfg.positive_ion,
                s.n_neg_ions,
                cfg.solvent_cfg.negative_ion,
                s.solute_charge,
                net_q,
            });
        }
        for (r.pose_reports) |pr| {
            std.debug.print("  [posebusters] {s} {s}:{d} ({d} atoms, {d} bonds): PB-valid={any} ({d}/{d}) | min_d={d:.2}A clash={d} vol_ov={d:.2}% ring_dev={d:.3}A\n", .{
                pr.compSlice(),
                pr.chainSlice(),
                pr.seq_id,
                pr.n_heavy_atoms,
                pr.n_bonds,
                pr.isPbValid(),
                pr.passedCount(),
                zfixer.posebusters.PoseReport.total_checks,
                pr.min_protein_dist,
                pr.n_protein_clashes,
                pr.volume_overlap * 100.0,
                pr.max_ring_dev,
            });
        }
    }

    if (json_path) |jp| {
        const jf = try std.Io.Dir.cwd().createFile(io, jp, .{});
        defer jf.close(io);
        var jbuf: [16 * 1024]u8 = undefined;
        var jfw = jf.writerStreaming(io, &jbuf);
        const jw = &jfw.interface;
        const r = res.report;
        try jw.print(
            "{{\n  \"version\": \"{s}\",\n  \"input\": \"{s}\",\n  \"output\": \"{s}\",\n  \"elapsed_ms\": {d:.2},\n  \"altlocs_removed\": {d},\n  \"nonstandard_replaced\": {d},\n  \"heterogens_removed\": {d},\n  \"mutations_applied\": {d},\n  \"missing_loops_built\": {d},\n  \"missing_residues_added\": {d},\n  \"used_zfold_inpaint\": {any},\n  \"holo_ligands_conditioned\": {d},\n  \"missing_heavy_atoms_added\": {d},\n  \"oxt_added\": {d},\n  \"disulfides\": {d},\n  \"hydrogens_added\": {d},\n  \"movers_optimized\": {d},\n  \"solvent_waters_added\": {d},\n  \"solvent_pos_ions\": {d},\n  \"solvent_neg_ions\": {d},\n  \"solvent_solute_charge\": {d},\n  \"solvent_box\": [{d:.3}, {d:.3}, {d:.3}],\n  \"final_chains\": {d},\n  \"final_residues\": {d},\n  \"final_atoms\": {d},\n  \"pose_reports\": [",
            .{
                build_options.version,
                in_path,
                out_path,
                ms,
                r.n_altlocs_removed,
                r.n_nonstandard_replaced,
                r.n_heterogens_removed,
                r.n_mutations_applied,
                r.n_missing_loops_built,
                r.n_missing_residues_added,
                r.used_zfold_inpaint,
                r.n_holo_ligands_conditioned,
                r.n_missing_heavy_atoms_added,
                r.n_oxt_added,
                r.n_disulfides,
                r.n_hydrogens_added,
                r.n_movers_optimized,
                r.solvent.n_waters_added,
                r.solvent.n_pos_ions,
                r.solvent.n_neg_ions,
                r.solvent.solute_charge,
                r.solvent.box.lx,
                r.solvent.box.ly,
                r.solvent.box.lz,
                r.n_final_chains,
                r.n_final_residues,
                r.n_final_atoms,
            },
        );
        if (r.pose_reports.len > 0) {
            try jw.writeAll("\n");
            for (r.pose_reports, 0..) |pr, idx| {
                const comma: []const u8 = if (idx + 1 < r.pose_reports.len) "," else "";
                try jw.print(
                    "    {{\"comp_id\": \"{s}\", \"chain\": \"{s}\", \"seq_id\": {d}, \"pb_valid\": {any}, \"passed\": {d}, \"total\": {d}, \"n_heavy_atoms\": {d}, \"n_bonds\": {d}, \"min_protein_dist\": {d:.3}, \"n_protein_clashes\": {d}, \"volume_overlap\": {d:.5}, \"max_ring_dev\": {d:.4}}}{s}\n",
                    .{
                        pr.compSlice(),
                        pr.chainSlice(),
                        pr.seq_id,
                        pr.isPbValid(),
                        pr.passedCount(),
                        zfixer.posebusters.PoseReport.total_checks,
                        pr.n_heavy_atoms,
                        pr.n_bonds,
                        pr.min_protein_dist,
                        pr.n_protein_clashes,
                        pr.volume_overlap,
                        pr.max_ring_dev,
                        comma,
                    },
                );
            }
            try jw.writeAll("  ]\n}\n");
        } else {
            try jw.writeAll("]\n}\n");
        }
        try jw.flush();
    }
}
