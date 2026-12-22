//! zpropka command-line entry point (port of propka/run.py, PROPKA 3.5.1,
//! LGPL-2.1).

const std = @import("std");
const zpropka = @import("zpropka");

fn defaultIo() std.Io {
    return std.Io.Threaded.global_single_threaded.io();
}

fn usage() void {
    std.debug.print(
        \\usage: zpropka [options] input.pdb
        \\
        \\Predict pKa values of ionizable groups (port of PROPKA {s}).
        \\Writes <stem>.pka in the current directory, like propka3.
        \\
        \\options:
        \\  -o, --output FILE         write the .pka file to FILE instead
        \\  --json FILE               also write per-group results as JSON
        \\  -i, --titrate_only LIST   only titrate residues "chain:resnum,..."
        \\  -c, --chain ID            only use chain ID (repeatable)
        \\  -k, --keep-protons        keep hydrogens from the input file
        \\  -p, --parameters FILE     use a custom propka.cfg
        \\  -q, --quiet               accepted for compatibility (no effect)
        \\  -h, --help                show this help
        \\
    , .{zpropka.propka_version});
}

fn readFile(gpa: std.mem.Allocator, path: []const u8) ![]u8 {
    return std.Io.Dir.cwd().readFileAlloc(defaultIo(), path, gpa, .limited(1 << 30));
}

fn writeFile(path: []const u8, data: []const u8) !void {
    const io = defaultIo();
    const file = try std.Io.Dir.cwd().createFile(io, path, .{});
    defer file.close(io);
    var buf: [8192]u8 = undefined;
    var fw = file.writer(io, &buf);
    try fw.interface.writeAll(data);
    try fw.interface.flush();
}

fn today() zpropka.output.Date {
    const now = std.Io.Clock.real.now(defaultIo());
    const secs: i64 = @intCast(@divFloor(now.toNanoseconds(), std.time.ns_per_s));
    const days: i64 = @divFloor(secs, 86400);
    // civil-from-days (Howard Hinnant)
    const z = days + 719468;
    const era = @divFloor(z, 146097);
    const doe = z - era * 146097;
    const yoe = @divFloor(doe - @divFloor(doe, 1460) + @divFloor(doe, 36524) - @divFloor(doe, 146096), 365);
    const doy = doe - (365 * yoe + @divFloor(yoe, 4) - @divFloor(yoe, 100));
    const mp = @divFloor(5 * doy + 2, 153);
    const d = doy - @divFloor(153 * mp + 2, 5) + 1;
    const m = if (mp < 10) mp + 3 else mp - 9;
    const y = yoe + era * 400 + @as(i64, if (m <= 2) 1 else 0);
    return .{ .year = y, .month = @intCast(m), .day = @intCast(d) };
}

pub fn main(init: std.process.Init) !void {
    const gpa = init.gpa;
    const arena = init.arena.allocator();
    const args = try init.minimal.args.toSlice(arena);

    var input_path: ?[]const u8 = null;
    var output_path: ?[]const u8 = null;
    var json_path: ?[]const u8 = null;
    var params_path: ?[]const u8 = null;
    var options: zpropka.Options = .{};
    var chains: std.ArrayList([]const u8) = .empty;

    // Expand "--option=value" into two arguments (argparse style).
    var expanded: std.ArrayList([]const u8) = .empty;
    for (args[1..]) |arg| {
        if (std.mem.startsWith(u8, arg, "--")) {
            if (std.mem.indexOfScalar(u8, arg, '=')) |eq_pos| {
                try expanded.append(arena, arg[0..eq_pos]);
                try expanded.append(arena, arg[eq_pos + 1 ..]);
                continue;
            }
        }
        try expanded.append(arena, arg);
    }

    var i: usize = 0;
    while (i < expanded.items.len) : (i += 1) {
        const a = expanded.items[i];
        const eql = std.mem.eql;
        const needs_value = eql(u8, a, "-o") or eql(u8, a, "--output") or eql(u8, a, "--json") or
            eql(u8, a, "-i") or eql(u8, a, "--titrate_only") or eql(u8, a, "-c") or eql(u8, a, "--chain") or
            eql(u8, a, "-p") or eql(u8, a, "--parameters");
        if (needs_value and i + 1 >= expanded.items.len) {
            std.debug.print("error: option {s} requires a value\n", .{a});
            std.process.exit(2);
        }
        if (eql(u8, a, "-h") or eql(u8, a, "--help")) {
            usage();
            return;
        } else if (eql(u8, a, "-o") or eql(u8, a, "--output")) {
            i += 1;
            output_path = expanded.items[i];
        } else if (eql(u8, a, "--json")) {
            i += 1;
            json_path = expanded.items[i];
        } else if (eql(u8, a, "-i") or eql(u8, a, "--titrate_only")) {
            i += 1;
            options.titrate_only = zpropka.lib.parseResList(arena, expanded.items[i]) catch {
                std.debug.print("error: invalid --titrate_only value '{s}'\n", .{expanded.items[i]});
                std.process.exit(2);
            };
        } else if (eql(u8, a, "-c") or eql(u8, a, "--chain")) {
            i += 1;
            try chains.append(arena, expanded.items[i]);
        } else if (eql(u8, a, "-p") or eql(u8, a, "--parameters")) {
            i += 1;
            params_path = expanded.items[i];
        } else if (eql(u8, a, "-k") or eql(u8, a, "--keep-protons")) {
            options.keep_protons = true;
        } else if (eql(u8, a, "-q") or eql(u8, a, "--quiet")) {
            // logging is not implemented; accepted for compatibility
        } else if (a.len > 1 and a[0] == '-') {
            std.debug.print("error: unknown option '{s}'\n", .{a});
            std.process.exit(2);
        } else {
            if (input_path != null) {
                std.debug.print("error: only one input file is supported\n", .{});
                std.process.exit(2);
            }
            input_path = a;
        }
    }
    const path = input_path orelse {
        usage();
        std.process.exit(1);
    };
    if (chains.items.len > 0) options.chains = chains.items;

    var params = zpropka.Parameters.init(gpa);
    defer params.deinit();
    if (params_path) |pp| {
        const text = try readFile(arena, pp);
        try params.parseText(text);
    } else {
        try params.parseText(zpropka.parameters.default_cfg);
    }

    if (!std.ascii.eqlIgnoreCase(std.fs.path.extension(path), ".pdb")) {
        std.debug.print("error: unknown input file type for {s} (expected .pdb)\n", .{path});
        std.process.exit(2);
    }
    const text = readFile(arena, path) catch |err| {
        std.debug.print("error: cannot read {s}: {s}\n", .{ path, @errorName(err) });
        std.process.exit(1);
    };
    const name = zpropka.input.pathStem(path);
    const mc = zpropka.runPdb(gpa, &params, text, name, options) catch |err| {
        std.debug.print("error: {s}: {s}\n", .{ path, @errorName(err) });
        std.process.exit(1);
    };
    defer mc.deinit();

    var out: std.Io.Writer.Allocating = .init(arena);
    try zpropka.output.writePka(&out.writer, mc, today());
    const pka_path = output_path orelse try arena.print("{s}.pka", .{name});
    try writeFile(pka_path, out.written());

    if (json_path) |jp| {
        var jout: std.Io.Writer.Allocating = .init(arena);
        try zpropka.json_output.writeJson(&jout.writer, mc, path);
        try writeFile(jp, jout.written());
    }
}
