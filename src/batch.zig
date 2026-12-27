//! Multithreaded Batch Processing Engine for `zfixer`.
//!
//! Processes directories (optionally recursive), file-list manifests (`.txt/.lst/.csv/.tsv`),
//! or explicit multi-file lists across a lock-free work-stealing thread pool, emitting
//! repaired structures plus structured CSV and JSON summaries with throughput metrics.

const std = @import("std");
const Allocator = std.mem.Allocator;
const zhyd = @import("zhyd");
const fixer = @import("fixer.zig");
const writer = @import("writer.zig");

pub const OutFormat = enum {
    cif,
    pdb,
    gro,

    pub fn ext(self: OutFormat) []const u8 {
        return switch (self) {
            .cif => "cif",
            .pdb => "pdb",
            .gro => "gro",
        };
    }
};

pub const BatchConfig = struct {
    inputs: []const []const u8 = &.{},
    out_dir: []const u8 = "fixed_out",
    out_format: OutFormat = .cif,
    write_outputs: bool = true,
    recursive: bool = false,
    skip_existing: bool = false,
    fail_fast: bool = false,
    limit: ?usize = null,
    n_threads: u32 = 0, // 0 = auto CPU count (or 1 when loop_engine == .zfold)
    summary_csv: ?[]const u8 = null,
    summary_json: ?[]const u8 = null,
    fix_cfg: fixer.FixConfig = .{},
    quiet: bool = false,
};

pub const FileStatus = enum {
    not_run,
    ok,
    skipped,
    err,

    pub fn asStr(self: FileStatus) []const u8 {
        return switch (self) {
            .not_run => "not_run",
            .ok => "ok",
            .skipped => "skipped",
            .err => "error",
        };
    }
};

pub const FileSummary = struct {
    input_path: []const u8 = "",
    output_path: ?[]const u8 = null,
    status: FileStatus = .not_run,
    error_name: ?[]const u8 = null,
    elapsed_ms: f64 = 0.0,
    altlocs_removed: u32 = 0,
    nonstandard_replaced: u32 = 0,
    heterogens_removed: u32 = 0,
    mutations_applied: u32 = 0,
    loops_built: u32 = 0,
    residues_added: u32 = 0,
    used_zfold: bool = false,
    heavy_atoms_added: u32 = 0,
    oxt_added: u32 = 0,
    disulfides: u32 = 0,
    hydrogens_added: u32 = 0,
    movers_optimized: u32 = 0,
    solvent_waters: u32 = 0,
    solvent_pos_ions: u32 = 0,
    solvent_neg_ions: u32 = 0,
    solute_charge: i32 = 0,
    n_ligands: u32 = 0,
    n_pb_valid: u32 = 0,
    final_chains: u32 = 0,
    final_residues: u32 = 0,
    final_atoms: u32 = 0,
};

pub const BatchSummary = struct {
    allocator: Allocator,
    files: [][]const u8,
    results: []FileSummary,
    threads_used: u32 = 1,
    wall_ms: f64 = 0.0,
    n_ok: u32 = 0,
    n_skipped: u32 = 0,
    n_failed: u32 = 0,
    total_atoms: u64 = 0,
    total_hydrogens: u64 = 0,
    total_loops: u64 = 0,
    total_residues_added: u64 = 0,
    total_solvent_waters: u64 = 0,
    total_ligands: u64 = 0,
    total_pb_valid: u64 = 0,

    pub fn throughputPerSec(self: *const BatchSummary) f64 {
        if (self.wall_ms <= 0.0) return 0.0;
        return @as(f64, @floatFromInt(self.n_ok + self.n_skipped + self.n_failed)) / (self.wall_ms / 1000.0);
    }

    pub fn deinit(self: *BatchSummary) void {
        for (self.results) |r| {
            if (r.output_path) |op| self.allocator.free(op);
        }
        self.allocator.free(self.results);
        for (self.files) |f| self.allocator.free(f);
        self.allocator.free(self.files);
        self.* = undefined;
    }
};

pub fn isStructureFile(name: []const u8) bool {
    return std.ascii.endsWithIgnoreCase(name, ".cif") or
        std.ascii.endsWithIgnoreCase(name, ".cif.gz") or
        std.ascii.endsWithIgnoreCase(name, ".pdb") or
        std.ascii.endsWithIgnoreCase(name, ".pdb.gz") or
        std.ascii.endsWithIgnoreCase(name, ".ent") or
        std.ascii.endsWithIgnoreCase(name, ".ent.gz");
}

fn isManifestFile(name: []const u8) bool {
    return std.ascii.endsWithIgnoreCase(name, ".txt") or
        std.ascii.endsWithIgnoreCase(name, ".lst") or
        std.ascii.endsWithIgnoreCase(name, ".list") or
        std.ascii.endsWithIgnoreCase(name, ".csv") or
        std.ascii.endsWithIgnoreCase(name, ".tsv");
}

fn stemOfStructure(path: []const u8) []const u8 {
    var base = std.fs.path.basename(path);
    if (std.ascii.endsWithIgnoreCase(base, ".gz")) {
        base = base[0 .. base.len - 3];
    }
    if (std.ascii.endsWithIgnoreCase(base, ".cif") or
        std.ascii.endsWithIgnoreCase(base, ".pdb") or
        std.ascii.endsWithIgnoreCase(base, ".ent"))
    {
        base = base[0 .. base.len - 4];
    }
    return if (base.len > 0) base else "structure";
}

fn scanDirRecursive(
    allocator: Allocator,
    io: std.Io,
    root_dir: []const u8,
    recursive: bool,
    out: *std.ArrayListUnmanaged([]const u8),
) !void {
    var pending: std.ArrayListUnmanaged([]const u8) = .empty;
    defer {
        for (pending.items) |d| allocator.free(d);
        pending.deinit(allocator);
    }
    try pending.append(allocator, try allocator.dupe(u8, root_dir));

    var idx: usize = 0;
    while (idx < pending.items.len) : (idx += 1) {
        const cur_dir = pending.items[idx];
        var dir = std.Io.Dir.cwd().openDir(io, cur_dir, .{ .iterate = true }) catch continue;
        defer dir.close(io);

        var iter = dir.iterate();
        while (try iter.next(io)) |entry| {
            if (entry.name.len == 0 or entry.name[0] == '.') continue;
            if (entry.kind == .directory) {
                if (recursive) {
                    const sub = try std.fs.path.join(allocator, &.{ cur_dir, entry.name });
                    try pending.append(allocator, sub);
                }
            } else if (entry.kind == .file or entry.kind == .sym_link) {
                if (isStructureFile(entry.name)) {
                    const full = try std.fs.path.join(allocator, &.{ cur_dir, entry.name });
                    try out.append(allocator, full);
                }
            }
        }
    }
}

/// Expand any mix of directories, manifest lists (`.txt/.csv/.tsv`), and direct file paths
/// into a deterministic sorted list of structure file paths.
pub fn collectInputFiles(
    allocator: Allocator,
    io: std.Io,
    inputs: []const []const u8,
    recursive: bool,
    limit: ?usize,
) ![][]const u8 {
    var out: std.ArrayListUnmanaged([]const u8) = .empty;
    errdefer {
        for (out.items) |p| allocator.free(p);
        out.deinit(allocator);
    }

    for (inputs) |spec| {
        if (std.Io.Dir.cwd().openDir(io, spec, .{ .iterate = true })) |d_opened| {
            var d = d_opened;
            d.close(io);
            try scanDirRecursive(allocator, io, spec, recursive, &out);
        } else |_| {
            if (isManifestFile(spec)) {
                const text = try std.Io.Dir.cwd().readFileAlloc(io, spec, allocator, .limited(64 * 1024 * 1024));
                defer allocator.free(text);
                var lines = std.mem.splitScalar(u8, text, '\n');
                while (lines.next()) |line_raw| {
                    const line = std.mem.trim(u8, line_raw, " \t\r");
                    if (line.len == 0 or line[0] == '#') continue;
                    // For CSV/TSV manifests, parse first column respecting quotes
                    var col = line;
                    if (line[0] == '"' or line[0] == '\'') {
                        const q = line[0];
                        if (std.mem.indexOfScalarPos(u8, line, 1, q)) |end_q| {
                            col = line[1..end_q];
                        } else {
                            col = std.mem.trim(u8, line, "\"'");
                        }
                    } else if (std.mem.indexOfAny(u8, line, ",\t")) |sep| {
                        col = std.mem.trim(u8, line[0..sep], " \"'");
                    } else {
                        col = std.mem.trim(u8, col, "\"'");
                    }
                    if (col.len == 0) continue;
                    // Skip common CSV headers like "path" or "file"
                    if (!isStructureFile(col) and (std.ascii.eqlIgnoreCase(col, "path") or
                        std.ascii.eqlIgnoreCase(col, "file") or
                        std.ascii.eqlIgnoreCase(col, "input") or
                        std.ascii.eqlIgnoreCase(col, "filename"))) continue;
                    try out.append(allocator, try allocator.dupe(u8, col));
                }
            } else {
                try out.append(allocator, try allocator.dupe(u8, spec));
            }
        }
    }

    std.mem.sort([]const u8, out.items, {}, struct {
        fn lt(_: void, a: []const u8, b: []const u8) bool {
            return std.mem.order(u8, a, b) == .lt;
        }
    }.lt);

    if (limit) |lim| {
        if (out.items.len > lim) {
            for (out.items[lim..]) |p| allocator.free(p);
            out.items.len = lim;
        }
    }

    return out.toOwnedSlice(allocator);
}

fn elapsedMs(t0: std.Io.Timestamp, t1: std.Io.Timestamp) f64 {
    return @as(f64, @floatFromInt(t0.durationTo(t1).nanoseconds)) / 1e6;
}

fn processOne(
    allocator: Allocator,
    io: std.Io,
    in_path: []const u8,
    out_rel_name: ?[]const u8,
    cfg: *const BatchConfig,
    worker_fix_cfg: fixer.FixConfig,
) FileSummary {
    const t0 = std.Io.Clock.awake.now(io);
    var fs = FileSummary{ .input_path = in_path, .status = .err };

    var out_path_owned: ?[]const u8 = null;
    if (cfg.write_outputs) {
        const stem = stemOfStructure(in_path);
        const owned_fallback = if (out_rel_name == null)
            std.fmt.allocPrint(allocator, "{s}.{s}", .{ stem, cfg.out_format.ext() }) catch |err| {
                fs.error_name = @errorName(err);
                return fs;
            }
        else
            null;
        defer if (owned_fallback) |f| allocator.free(f);
        const rel = out_rel_name orelse owned_fallback.?;
        out_path_owned = std.fs.path.join(allocator, &.{ cfg.out_dir, rel }) catch |err| {
            fs.error_name = @errorName(err);
            return fs;
        };
        fs.output_path = out_path_owned;

        if (std.fs.path.dirname(out_path_owned.?)) |parent| {
            if (parent.len > 0) {
                std.Io.Dir.cwd().createDirPath(io, parent) catch {};
            }
        }

        if (cfg.skip_existing) {
            if (std.Io.Dir.cwd().access(io, out_path_owned.?, .{})) |_| {
                fs.status = .skipped;
                fs.elapsed_ms = elapsedMs(t0, std.Io.Clock.awake.now(io));
                return fs;
            } else |_| {}
        }
    }

    const raw = zhyd.run.readFile(allocator, in_path) catch |err| {
        fs.status = .err;
        fs.error_name = @errorName(err);
        fs.elapsed_ms = elapsedMs(t0, std.Io.Clock.awake.now(io));
        return fs;
    };
    defer allocator.free(raw);

    const is_pdb = (zhyd.run.detectFormat(in_path) == .pdb);
    var res = fixer.fixBufferWithIo(allocator, io, raw, is_pdb, worker_fix_cfg) catch |err| {
        fs.status = .err;
        fs.error_name = @errorName(err);
        fs.elapsed_ms = elapsedMs(t0, std.Io.Clock.awake.now(io));
        return fs;
    };
    defer res.model.deinit();
    defer res.report.deinit();

    if (out_path_owned) |op| {
        // Atomic write via temp file + rename to prevent partial/corrupted files on crash or interrupt
        const tmp_op = std.fmt.allocPrint(allocator, "{s}.tmp.{d}", .{ op, @intFromPtr(&res) }) catch |err| {
            fs.status = .err;
            fs.error_name = @errorName(err);
            fs.elapsed_ms = elapsedMs(t0, std.Io.Clock.awake.now(io));
            return fs;
        };
        defer allocator.free(tmp_op);
        writer.writeStructure(io, tmp_op, &res.model, res.report.disulfides, res.report.solvent.box) catch |err| {
            std.Io.Dir.cwd().deleteFile(io, tmp_op) catch {};
            fs.status = .err;
            fs.error_name = @errorName(err);
            fs.elapsed_ms = elapsedMs(t0, std.Io.Clock.awake.now(io));
            return fs;
        };
        std.Io.Dir.cwd().rename(tmp_op, std.Io.Dir.cwd(), op, io) catch |err| {
            std.Io.Dir.cwd().deleteFile(io, tmp_op) catch {};
            fs.status = .err;
            fs.error_name = @errorName(err);
            fs.elapsed_ms = elapsedMs(t0, std.Io.Clock.awake.now(io));
            return fs;
        };
    }

    const r = res.report;
    var n_pb_valid: u32 = 0;
    for (r.pose_reports) |pr| {
        if (pr.isPbValid()) n_pb_valid += 1;
    }

    fs.status = .ok;
    fs.elapsed_ms = elapsedMs(t0, std.Io.Clock.awake.now(io));
    fs.altlocs_removed = r.n_altlocs_removed;
    fs.nonstandard_replaced = r.n_nonstandard_replaced;
    fs.heterogens_removed = r.n_heterogens_removed;
    fs.mutations_applied = r.n_mutations_applied;
    fs.loops_built = r.n_missing_loops_built;
    fs.residues_added = r.n_missing_residues_added;
    fs.used_zfold = r.used_zfold_inpaint;
    fs.heavy_atoms_added = r.n_missing_heavy_atoms_added;
    fs.oxt_added = r.n_oxt_added;
    fs.disulfides = r.n_disulfides;
    fs.hydrogens_added = r.n_hydrogens_added;
    fs.movers_optimized = r.n_movers_optimized;
    fs.solvent_waters = r.solvent.n_waters_added;
    fs.solvent_pos_ions = r.solvent.n_pos_ions;
    fs.solvent_neg_ions = r.solvent.n_neg_ions;
    fs.solute_charge = r.solvent.solute_charge;
    fs.n_ligands = @intCast(r.pose_reports.len);
    fs.n_pb_valid = n_pb_valid;
    fs.final_chains = r.n_final_chains;
    fs.final_residues = r.n_final_residues;
    fs.final_atoms = r.n_final_atoms;
    return fs;
}

const WorkerCtx = struct {
    allocator: Allocator,
    io: std.Io,
    files: []const []const u8,
    out_names: []const []const u8,
    dispatch_order: []const usize,
    results: []FileSummary,
    cfg: *const BatchConfig,
    worker_fix_cfg: fixer.FixConfig,
    next_idx: std.atomic.Value(usize),
    done_count: std.atomic.Value(usize),
    err_count: std.atomic.Value(usize),
    abort: std.atomic.Value(bool),
    t_start: std.Io.Timestamp,
};

fn workerFn(ctx: *WorkerCtx) void {
    while (true) {
        if (ctx.cfg.fail_fast and ctx.abort.load(.acquire)) break;
        const job_i = ctx.next_idx.fetchAdd(1, .monotonic);
        if (job_i >= ctx.dispatch_order.len) break;
        const idx = ctx.dispatch_order[job_i];

        const rel: ?[]const u8 = if (idx < ctx.out_names.len) ctx.out_names[idx] else null;
        const fs = processOne(ctx.allocator, ctx.io, ctx.files[idx], rel, ctx.cfg, ctx.worker_fix_cfg);
        ctx.results[idx] = fs;
        if (fs.status == .err) {
            _ = ctx.err_count.fetchAdd(1, .monotonic);
            if (ctx.cfg.fail_fast) ctx.abort.store(true, .release);
        }
        const done = ctx.done_count.fetchAdd(1, .monotonic) + 1;
        if (!ctx.cfg.quiet and (done == ctx.files.len or done % 25 == 0)) {
            const ms = elapsedMs(ctx.t_start, std.Io.Clock.awake.now(ctx.io));
            const rate = if (ms > 0.0) @as(f64, @floatFromInt(done)) / (ms / 1000.0) else 0.0;
            std.debug.print("\r  [batch] {d}/{d} done (err={d}, {d:.1} struct/s)   ", .{
                done, ctx.files.len, ctx.err_count.load(.monotonic), rate,
            });
        }
    }
}

/// Run multithreaded batch repair / validation over all discovered inputs.
pub fn runBatch(allocator: Allocator, io: std.Io, cfg: BatchConfig) !BatchSummary {
    const t0 = std.Io.Clock.awake.now(io);
    const files = try collectInputFiles(allocator, io, cfg.inputs, cfg.recursive, cfg.limit);
    errdefer {
        for (files) |f| allocator.free(f);
        allocator.free(files);
    }

    if (cfg.write_outputs and files.len > 0) {
        try std.Io.Dir.cwd().createDirPath(io, cfg.out_dir);
    }

    const results = try allocator.alloc(FileSummary, files.len);
    errdefer {
        for (results) |r| {
            if (r.output_path) |op| allocator.free(op);
        }
        allocator.free(results);
    }
    for (results, files) |*r, f| r.* = .{ .input_path = f, .status = .not_run };

    // Build collision-free unique output filenames (prevent concurrent write race on --recursive or mixed .pdb/.cif stems!)
    const out_names = try allocator.alloc([]const u8, files.len);
    defer {
        for (out_names) |on| if (on.len > 0) allocator.free(on);
        allocator.free(out_names);
    }
    @memset(out_names, "");
    {
        var used = std.StringHashMap(u32).init(allocator);
        defer used.deinit();
        for (files, 0..) |f, i| {
            const stem = stemOfStructure(f);
            const base_name = try std.fmt.allocPrint(allocator, "{s}.{s}", .{ stem, cfg.out_format.ext() });
            if (used.getPtr(base_name)) |cnt| {
                cnt.* += 1;
                const dedup = try std.fmt.allocPrint(allocator, "{s}_{d}.{s}", .{ stem, cnt.*, cfg.out_format.ext() });
                allocator.free(base_name);
                out_names[i] = dedup;
            } else {
                try used.put(base_name, 1);
                out_names[i] = base_name;
            }
        }
    }

    // Resolve thread count: default to CPU count (or 1 when invoking GPU zfold --inpaint)
    const cpu_n: u32 = @intCast(std.Thread.getCpuCount() catch 4);
    var n_threads: u32 = if (cfg.n_threads > 0)
        cfg.n_threads
    else if (cfg.fix_cfg.loop_engine == .zfold)
        1
    else
        cpu_n;
    if (files.len == 0) n_threads = 1 else n_threads = @min(n_threads, @as(u32, @intCast(files.len)));
    if (n_threads == 0) n_threads = 1;

    // Load CCD dictionary ONCE before spawning worker threads and share read-only across all threads.
    var owned_ccd: ?zhyd.ccd.ComponentDict = null;
    defer if (owned_ccd) |*d| d.deinit();

    var worker_fix_cfg = cfg.fix_cfg;
    worker_fix_cfg.quiet = true;
    if (worker_fix_cfg.ccd_dict == null and worker_fix_cfg.ccd_path != null and worker_fix_cfg.add_hydrogens and files.len > 0) {
        const ccd_t0 = std.Io.Clock.awake.now(io);
        owned_ccd = try fixer.loadCcdDict(allocator, worker_fix_cfg.ccd_path.?);
        worker_fix_cfg.ccd_dict = &owned_ccd.?;
        worker_fix_cfg.ccd_path = null;
        if (!cfg.quiet) {
            std.debug.print("  [batch] loaded CCD dictionary ({d} components) in {d:.1} ms\n", .{
                owned_ccd.?.components.count(),
                elapsedMs(ccd_t0, std.Io.Clock.awake.now(io)),
            });
        }
    }
    // Keep per-file zhyd optimization single-threaded in batch mode so `--threads 1` respects
    // the thread cap and `--threads 1` vs `--threads N` produce byte-for-byte identical results.
    worker_fix_cfg.opt_threads = 1;

    // LPT (Longest-Processing-Time-First) dispatch order: start largest files first
    // so giant complexes never become a single-thread straggler tail, while keeping
    // `files` and `results` (CSV/JSON) in deterministic alphabetical order.
    const dispatch_order = try allocator.alloc(usize, files.len);
    defer allocator.free(dispatch_order);
    const file_sizes = try allocator.alloc(u64, files.len);
    defer allocator.free(file_sizes);
    for (files, 0..) |f, i| {
        dispatch_order[i] = i;
        file_sizes[i] = if (n_threads > 1) blk: {
            const st = std.Io.Dir.cwd().statFile(io, f, .{}) catch break :blk 0;
            break :blk st.size;
        } else 0;
    }
    if (n_threads > 1 and files.len > 1) {
        const Ctx = struct { sizes: []const u64 };
        std.mem.sort(usize, dispatch_order, Ctx{ .sizes = file_sizes }, struct {
            fn lt(c: Ctx, a: usize, b: usize) bool {
                return c.sizes[a] > c.sizes[b];
            }
        }.lt);
    }

    var ctx = WorkerCtx{
        .allocator = allocator,
        .io = io,
        .files = files,
        .out_names = out_names,
        .dispatch_order = dispatch_order,
        .results = results,
        .cfg = &cfg,
        .worker_fix_cfg = worker_fix_cfg,
        .next_idx = std.atomic.Value(usize).init(0),
        .done_count = std.atomic.Value(usize).init(0),
        .err_count = std.atomic.Value(usize).init(0),
        .abort = std.atomic.Value(bool).init(false),
        .t_start = t0,
    };

    if (n_threads == 1) {
        workerFn(&ctx);
    } else {
        const workers = try allocator.alloc(?std.Thread, n_threads);
        defer allocator.free(workers);
        @memset(workers, null);
        // Ensure spawned workers are aborted and joined if Thread.spawn fails mid-loop (fixes UAF!)
        defer {
            ctx.abort.store(true, .release);
            for (workers) |w_opt| {
                if (w_opt) |th| th.join();
            }
        }
        for (0..n_threads) |ti| {
            workers[ti] = try std.Thread.spawn(.{}, workerFn, .{&ctx});
        }
    }

    if (!cfg.quiet and files.len > 0) {
        std.debug.print("\n", .{});
    }

    const wall_ms = elapsedMs(t0, std.Io.Clock.awake.now(io));
    var summary = BatchSummary{
        .allocator = allocator,
        .files = files,
        .results = results,
        .threads_used = n_threads,
        .wall_ms = wall_ms,
    };
    for (results) |r| {
        switch (r.status) {
            .ok => {
                summary.n_ok += 1;
                summary.total_atoms += r.final_atoms;
                summary.total_hydrogens += r.hydrogens_added;
                summary.total_loops += r.loops_built;
                summary.total_residues_added += r.residues_added;
                summary.total_solvent_waters += r.solvent_waters;
                summary.total_ligands += r.n_ligands;
                summary.total_pb_valid += r.n_pb_valid;
            },
            .skipped => summary.n_skipped += 1,
            .err => summary.n_failed += 1,
            .not_run => {},
        }
    }

    if (cfg.summary_csv) |csv_p| {
        try writeCsvSummary(io, csv_p, &summary);
    }
    if (cfg.summary_json) |json_p| {
        try writeJsonSummary(io, json_p, "0.1.0", &summary);
    }
    return summary;
}

fn writeCsvEscaped(w: anytype, s: []const u8) !void {
    try w.writeByte('"');
    for (s) |c| {
        if (c == '"') {
            try w.writeAll("\"\"");
        } else if (c == '\r' or c == '\n') {
            try w.writeByte(' ');
        } else {
            try w.writeByte(c);
        }
    }
    try w.writeByte('"');
}

fn writeJsonEscaped(w: anytype, s: []const u8) !void {
    try w.writeByte('"');
    for (s) |c| {
        switch (c) {
            '"' => try w.writeAll("\\\""),
            '\\' => try w.writeAll("\\\\"),
            '\n' => try w.writeAll("\\n"),
            '\r' => try w.writeAll("\\r"),
            '\t' => try w.writeAll("\\t"),
            else => {
                if (c < 0x20) {
                    try w.print("\\u{x:0>4}", .{c});
                } else {
                    try w.writeByte(c);
                }
            },
        }
    }
    try w.writeByte('"');
}

fn finiteOrZero(v: f64) f64 {
    return if (std.math.isFinite(v)) v else 0.0;
}

pub fn writeCsvSummary(io: std.Io, path: []const u8, s: *const BatchSummary) !void {
    const file = try std.Io.Dir.cwd().createFile(io, path, .{});
    defer file.close(io);
    var buf: [32 * 1024]u8 = undefined;
    var fw = file.writerStreaming(io, &buf);
    const w = &fw.interface;
    try w.writeAll("input,output,status,error,elapsed_ms,altlocs_removed,nonstandard_replaced,heterogens_removed,loops_built,residues_added,heavy_atoms_added,oxt_added,disulfides,hydrogens_added,solvent_waters,pos_ions,neg_ions,solute_charge,ligands,pb_valid,final_chains,final_residues,final_atoms\n");
    for (s.results) |r| {
        try writeCsvEscaped(w, r.input_path);
        try w.writeByte(',');
        try writeCsvEscaped(w, r.output_path orelse "");
        try w.writeByte(',');
        try w.writeAll(r.status.asStr());
        try w.writeByte(',');
        try writeCsvEscaped(w, r.error_name orelse "");
        try w.print(",{d:.2},{d},{d},{d},{d},{d},{d},{d},{d},{d},{d},{d},{d},{d},{d},{d},{d},{d},{d}\n", .{
            finiteOrZero(r.elapsed_ms),
            r.altlocs_removed,
            r.nonstandard_replaced,
            r.heterogens_removed,
            r.loops_built,
            r.residues_added,
            r.heavy_atoms_added,
            r.oxt_added,
            r.disulfides,
            r.hydrogens_added,
            r.solvent_waters,
            r.solvent_pos_ions,
            r.solvent_neg_ions,
            r.solute_charge,
            r.n_ligands,
            r.n_pb_valid,
            r.final_chains,
            r.final_residues,
            r.final_atoms,
        });
    }
    try w.flush();
}

pub fn writeJsonSummary(io: std.Io, path: []const u8, version: []const u8, s: *const BatchSummary) !void {
    const file = try std.Io.Dir.cwd().createFile(io, path, .{});
    defer file.close(io);
    var buf: [32 * 1024]u8 = undefined;
    var fw = file.writerStreaming(io, &buf);
    const w = &fw.interface;
    try w.writeAll("{\n  \"version\": ");
    try writeJsonEscaped(w, version);
    try w.print(
        ",\n  \"total_files\": {d},\n  \"ok\": {d},\n  \"skipped\": {d},\n  \"failed\": {d},\n  \"threads\": {d},\n  \"wall_ms\": {d:.2},\n  \"throughput_per_sec\": {d:.2},\n  \"total_atoms\": {d},\n  \"total_hydrogens\": {d},\n  \"total_loops\": {d},\n  \"total_residues_added\": {d},\n  \"total_solvent_waters\": {d},\n  \"total_ligands\": {d},\n  \"total_pb_valid\": {d},\n  \"files\": [\n",
        .{
            s.files.len,
            s.n_ok,
            s.n_skipped,
            s.n_failed,
            s.threads_used,
            finiteOrZero(s.wall_ms),
            finiteOrZero(s.throughputPerSec()),
            s.total_atoms,
            s.total_hydrogens,
            s.total_loops,
            s.total_residues_added,
            s.total_solvent_waters,
            s.total_ligands,
            s.total_pb_valid,
        },
    );
    for (s.results, 0..) |r, idx| {
        const comma: []const u8 = if (idx + 1 < s.results.len) "," else "";
        try w.writeAll("    {\"input\": ");
        try writeJsonEscaped(w, r.input_path);
        try w.writeAll(", \"output\": ");
        try writeJsonEscaped(w, r.output_path orelse "");
        try w.writeAll(", \"status\": ");
        try writeJsonEscaped(w, r.status.asStr());
        try w.writeAll(", \"error\": ");
        try writeJsonEscaped(w, r.error_name orelse "");
        try w.print(
            ", \"elapsed_ms\": {d:.2}, \"loops\": {d}, \"hydrogens\": {d}, \"ligands\": {d}, \"pb_valid\": {d}, \"final_atoms\": {d}}}{s}\n",
            .{
                finiteOrZero(r.elapsed_ms),
                r.loops_built,
                r.hydrogens_added,
                r.n_ligands,
                r.n_pb_valid,
                r.final_atoms,
                comma,
            },
        );
    }
    try w.writeAll("  ]\n}\n");
    try w.flush();
}

test "runBatch processes directory in parallel, handles bad files gracefully, and supports skip_existing" {
    const allocator = std.testing.allocator;
    const io = std.Io.Threaded.global_single_threaded.io();

    const base_dir = "/tmp/zfixer_batch_unit_test";
    const in_dir = "/tmp/zfixer_batch_unit_test/in";
    const out_dir = "/tmp/zfixer_batch_unit_test/out";
    const csv_path = "/tmp/zfixer_batch_unit_test/summary.csv";
    const json_path = "/tmp/zfixer_batch_unit_test/summary.json";

    std.Io.Dir.cwd().deleteTree(io, base_dir) catch {};
    defer std.Io.Dir.cwd().deleteTree(io, base_dir) catch {};

    try std.Io.Dir.cwd().createDirPath(io, in_dir);

    const mini_pdb =
        \\ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 10.00           N
        \\ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 10.00           C
        \\ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00 10.00           C
        \\ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00 10.00           O
        \\ATOM      5  CB  ALA A   1       1.986  -0.771  -1.209  1.00 10.00           C
        \\END
        \\
    ;
    const files_to_write = [_]struct { name: []const u8, data: []const u8 }{
        .{ .name = "a.pdb", .data = mini_pdb },
        .{ .name = "b.pdb", .data = mini_pdb },
        .{ .name = "c.pdb", .data = mini_pdb },
        .{ .name = "broken.pdb", .data = "NOT A PDB FILE\n" },
    };
    for (files_to_write) |fw_item| {
        const p = try std.fs.path.join(allocator, &.{ in_dir, fw_item.name });
        defer allocator.free(p);
        const f = try std.Io.Dir.cwd().createFile(io, p, .{});
        defer f.close(io);
        try f.writeStreamingAll(io, fw_item.data);
    }

    // 1. Parallel run with 2 workers
    const inputs = [_][]const u8{in_dir};
    var sum = try runBatch(allocator, io, .{
        .inputs = &inputs,
        .out_dir = out_dir,
        .out_format = .cif,
        .n_threads = 2,
        .summary_csv = csv_path,
        .quiet = true,
        .fix_cfg = .{ .ph = 7.4 },
    });
    defer sum.deinit();
    try writeJsonSummary(io, json_path, "test", &sum);

    try std.testing.expectEqual(@as(usize, 4), sum.files.len);
    try std.testing.expectEqual(@as(u32, 3), sum.n_ok);
    try std.testing.expectEqual(@as(u32, 1), sum.n_failed);
    try std.testing.expect(sum.total_hydrogens >= 15);

    // 2. Re-run with skip_existing=true -> 3 skipped, 1 failed (broken.pdb had no output)
    var sum2 = try runBatch(allocator, io, .{
        .inputs = &inputs,
        .out_dir = out_dir,
        .out_format = .cif,
        .skip_existing = true,
        .n_threads = 2,
        .quiet = true,
    });
    defer sum2.deinit();
    try std.testing.expectEqual(@as(u32, 3), sum2.n_skipped);
    try std.testing.expectEqual(@as(u32, 0), sum2.n_ok);
    try std.testing.expectEqual(@as(u32, 1), sum2.n_failed);
}

test "runBatch shares a single preloaded .zccd dictionary read-only across worker threads" {
    const allocator = std.testing.allocator;
    const io = std.Io.Threaded.global_single_threaded.io();

    const base_dir = "/tmp/zfixer_batch_ccd_unit_test";
    const in_dir = "/tmp/zfixer_batch_ccd_unit_test/in";
    const out1_dir = "/tmp/zfixer_batch_ccd_unit_test/out1";
    const out2_dir = "/tmp/zfixer_batch_ccd_unit_test/out2";
    const zccd_path = "/tmp/zfixer_batch_ccd_unit_test/mini.zccd";

    std.Io.Dir.cwd().deleteTree(io, base_dir) catch {};
    defer std.Io.Dir.cwd().deleteTree(io, base_dir) catch {};

    try std.Io.Dir.cwd().createDirPath(io, in_dir);

    // Compile a tiny .zccd binary cache for ethanol (EOH)
    const mini_ccd =
        \\data_EOH
        \\_chem_comp.id EOH
        \\_chem_comp.type NON-POLYMER
        \\loop_
        \\_chem_comp_atom.atom_id
        \\_chem_comp_atom.type_symbol
        \\_chem_comp_atom.charge
        \\_chem_comp_atom.pdbx_leaving_atom_flag
        \\C1  C 0 N
        \\C2  C 0 N
        \\O   O 0 N
        \\H11 H 0 N
        \\H12 H 0 N
        \\H13 H 0 N
        \\H21 H 0 N
        \\H22 H 0 N
        \\HO  H 0 N
        \\loop_
        \\_chem_comp_bond.atom_id_1
        \\_chem_comp_bond.atom_id_2
        \\_chem_comp_bond.value_order
        \\_chem_comp_bond.pdbx_aromatic_flag
        \\C1 C2  SING N
        \\C2 O   SING N
        \\C1 H11 SING N
        \\C1 H12 SING N
        \\C1 H13 SING N
        \\C2 H21 SING N
        \\C2 H22 SING N
        \\O  HO  SING N
        \\
    ;
    var ccd_dict = try zhyd.ccd.parseComponentDict(allocator, mini_ccd);
    defer ccd_dict.deinit();
    {
        const f = try std.Io.Dir.cwd().createFile(io, zccd_path, .{});
        defer f.close(io);
        var buf: [4096]u8 = undefined;
        var fw = f.writerStreaming(io, &buf);
        try zhyd.ccd_binary.writeDict(&fw.interface, &ccd_dict);
        try fw.interface.flush();
    }

    const holo_pdb =
        \\ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00 10.00           N
        \\ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00 10.00           C
        \\ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00 10.00           C
        \\ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00 10.00           O
        \\ATOM      5  CB  ALA A   1       1.986  -0.771  -1.209  1.00 10.00           C
        \\HETATM    6  C1  EOH B 101      10.000   0.000   0.000  1.00 15.00           C
        \\HETATM    7  C2  EOH B 101      11.520   0.000   0.000  1.00 15.00           C
        \\HETATM    8  O   EOH B 101      12.010   1.340   0.000  1.00 15.00           O
        \\END
        \\
    ;
    for ([_][]const u8{ "h1.pdb", "h2.pdb", "h3.pdb", "h4.pdb" }) |name| {
        const p = try std.fs.path.join(allocator, &.{ in_dir, name });
        defer allocator.free(p);
        const f = try std.Io.Dir.cwd().createFile(io, p, .{});
        defer f.close(io);
        try f.writeStreamingAll(io, holo_pdb);
    }

    const inputs = [_][]const u8{in_dir};
    var sum1 = try runBatch(allocator, io, .{
        .inputs = &inputs,
        .out_dir = out1_dir,
        .out_format = .cif,
        .n_threads = 1,
        .quiet = true,
        .fix_cfg = .{ .ph = 7.4, .ccd_path = zccd_path },
    });
    defer sum1.deinit();

    var sum2 = try runBatch(allocator, io, .{
        .inputs = &inputs,
        .out_dir = out2_dir,
        .out_format = .cif,
        .n_threads = 2,
        .quiet = true,
        .fix_cfg = .{ .ph = 7.4, .ccd_path = zccd_path },
    });
    defer sum2.deinit();

    try std.testing.expectEqual(@as(u32, 4), sum1.n_ok);
    try std.testing.expectEqual(@as(u32, 4), sum2.n_ok);
    try std.testing.expectEqual(sum1.total_hydrogens, sum2.total_hydrogens);
    try std.testing.expectEqual(@as(u64, 4 * (7 + 6)), sum1.total_hydrogens);
}
