//! SEQRES / MODRES (PDB) and _entity_poly_seq / _struct_asym (mmCIF) sequence extraction
//! plus Gotoh affine-gap alignment for exact missing-residue / missing-loop detection.

const std = @import("std");
const Allocator = std.mem.Allocator;
const zhyd = @import("zhyd");
const templates = @import("templates.zig");

pub const ChainSeq = struct {
    chain_id: [8]u8 = @splat(' '),
    chain_id_len: u8 = 0,
    residues: [][4]u8, // 3-letter comp_id per sequence position (padded/trimmed via len)
    res_lens: []u8,

    pub fn chainSlice(self: *const ChainSeq) []const u8 {
        return self.chain_id[0..self.chain_id_len];
    }

    pub fn resSlice(self: *const ChainSeq, i: usize) []const u8 {
        return self.residues[i][0..self.res_lens[i]];
    }

    pub fn deinit(self: *ChainSeq, allocator: Allocator) void {
        allocator.free(self.residues);
        allocator.free(self.res_lens);
    }
};

pub const ModResRecord = struct {
    chain_id: [8]u8 = @splat(' '),
    chain_id_len: u8 = 0,
    res_seq: i32 = 0,
    mod_name: [5]u8 = @splat(' '),
    mod_len: u8 = 0,
    std_name: [5]u8 = @splat(' '),
    std_len: u8 = 0,

    pub fn chainSlice(self: *const ModResRecord) []const u8 {
        return self.chain_id[0..self.chain_id_len];
    }
    pub fn modSlice(self: *const ModResRecord) []const u8 {
        return self.mod_name[0..self.mod_len];
    }
    pub fn stdSlice(self: *const ModResRecord) []const u8 {
        return self.std_name[0..self.std_len];
    }
};

pub const FileMetadata = struct {
    allocator: Allocator,
    sequences: []ChainSeq,
    modres: []ModResRecord,

    pub fn deinit(self: *FileMetadata) void {
        for (self.sequences) |*s| s.deinit(self.allocator);
        self.allocator.free(self.sequences);
        self.allocator.free(self.modres);
        self.* = undefined;
    }

    pub fn findChainSeq(self: *const FileMetadata, chain_id: []const u8) ?*const ChainSeq {
        for (self.sequences) |*s| {
            if (std.mem.eql(u8, s.chainSlice(), chain_id)) return s;
        }
        return null;
    }

    pub fn findModResStd(self: *const FileMetadata, chain_id: []const u8, auth_seq: i32, mod_name: []const u8) ?[]const u8 {
        for (self.modres) |*m| {
            if (std.mem.eql(u8, m.chainSlice(), chain_id) and
                m.res_seq == auth_seq and
                std.mem.eql(u8, m.modSlice(), mod_name))
            {
                return m.stdSlice();
            }
        }
        return null;
    }
};

/// Parse PDB `SEQRES` and `MODRES` records.
pub fn parsePdbMetadata(allocator: Allocator, raw: []const u8) !FileMetadata {
    const Acc = struct {
        cid: [8]u8 = @splat(' '),
        clen: u8 = 0,
        res: std.ArrayListUnmanaged([4]u8) = .empty,
        lens: std.ArrayListUnmanaged(u8) = .empty,
    };
    var chains: std.ArrayListUnmanaged(Acc) = .empty;
    defer {
        for (chains.items) |*c| {
            c.res.deinit(allocator);
            c.lens.deinit(allocator);
        }
        chains.deinit(allocator);
    }
    var mods: std.ArrayListUnmanaged(ModResRecord) = .empty;
    errdefer mods.deinit(allocator);

    var lines = std.mem.splitScalar(u8, raw, '\n');
    while (lines.next()) |line_raw| {
        const line = std.mem.trimEnd(u8, line_raw, "\r");
        if (line.len >= 20 and std.mem.startsWith(u8, line, "SEQRES")) {
            const cid_ch = line[11];
            const cid_str: []const u8 = if (cid_ch == ' ') " " else line[11..12];
            var found: ?usize = null;
            for (chains.items, 0..) |*c, ci| {
                if (std.mem.eql(u8, c.cid[0..c.clen], cid_str)) {
                    found = ci;
                    break;
                }
            }
            const cidx = found orelse blk: {
                var a = Acc{};
                a.cid[0] = cid_str[0];
                a.clen = 1;
                try chains.append(allocator, a);
                break :blk chains.items.len - 1;
            };
            const seq_end_col = @min(line.len, 70);
            var tok_it = std.mem.tokenizeAny(u8, line[19..seq_end_col], " \t");
            while (tok_it.next()) |tok| {
                var rb: [4]u8 = @splat(' ');
                const rl: usize = @min(tok.len, 4);
                @memcpy(rb[0..rl], tok[0..rl]);
                try chains.items[cidx].res.append(allocator, rb);
                try chains.items[cidx].lens.append(allocator, @intCast(rl));
            }
        } else if (line.len >= 27 and std.mem.startsWith(u8, line, "MODRES")) {
            const mod_s = std.mem.trim(u8, line[12..15], " ");
            const cid_raw = line[16..17];
            const cid_s: []const u8 = if (cid_raw[0] == ' ') " " else cid_raw;
            const seq_s = std.mem.trim(u8, line[18..22], " ");
            const std_s = std.mem.trim(u8, line[24..@min(line.len, 27)], " ");
            const seq_n = std.fmt.parseInt(i32, seq_s, 10) catch continue;
            if (mod_s.len == 0 or std_s.len == 0) continue;
            var rec = ModResRecord{ .res_seq = seq_n };
            const cl = @min(cid_s.len, 8);
            @memcpy(rec.chain_id[0..cl], cid_s[0..cl]);
            rec.chain_id_len = @intCast(cl);
            const ml = @min(mod_s.len, 5);
            @memcpy(rec.mod_name[0..ml], mod_s[0..ml]);
            rec.mod_len = @intCast(ml);
            const sl = @min(std_s.len, 5);
            @memcpy(rec.std_name[0..sl], std_s[0..sl]);
            rec.std_len = @intCast(sl);
            try mods.append(allocator, rec);
        }
    }

    const seqs = try allocator.alloc(ChainSeq, chains.items.len);
    for (chains.items, 0..) |*c, i| {
        seqs[i] = .{
            .chain_id = c.cid,
            .chain_id_len = c.clen,
            .residues = try c.res.toOwnedSlice(allocator),
            .res_lens = try c.lens.toOwnedSlice(allocator),
        };
    }
    return .{
        .allocator = allocator,
        .sequences = seqs,
        .modres = try mods.toOwnedSlice(allocator),
    };
}

/// Extract canonical sequences & modified residues from a parsed mmCIF `zhyd.cif.Block`.
pub fn parseCifMetadata(allocator: Allocator, block: *const zhyd.cif.Block) !FileMetadata {
    // Map entity_id -> list of comp_id from _entity_poly_seq
    const EntSeq = struct {
        ent_id: []const u8,
        res: std.ArrayListUnmanaged([4]u8) = .empty,
        lens: std.ArrayListUnmanaged(u8) = .empty,
    };
    var ent_seqs: std.ArrayListUnmanaged(EntSeq) = .empty;
    defer {
        for (ent_seqs.items) |*e| {
            e.res.deinit(allocator);
            e.lens.deinit(allocator);
        }
        ent_seqs.deinit(allocator);
    }

    if (block.findLoop("_entity_poly_seq.mon_id")) |lp| {
        const ent_c = lp.findTag("_entity_poly_seq.entity_id");
        const mon_c = lp.findTag("_entity_poly_seq.mon_id");
        const num_c = lp.findTag("_entity_poly_seq.num");
        if (ent_c != null and mon_c != null) {
            var last_ent: []const u8 = "";
            var last_num: []const u8 = "";
            for (0..lp.length()) |r| {
                const eid = lp.val(r, ent_c.?) orelse continue;
                const mon = lp.val(r, mon_c.?) orelse continue;
                // Skip microheterogeneity duplicate sequence positions (same entity_id + num)
                if (num_c) |nc| {
                    const num_s = lp.val(r, nc) orelse "";
                    if (std.mem.eql(u8, eid, last_ent) and std.mem.eql(u8, num_s, last_num)) continue;
                    last_ent = eid;
                    last_num = num_s;
                }
                var found: ?usize = null;
                for (ent_seqs.items, 0..) |*e, ei| {
                    if (std.mem.eql(u8, e.ent_id, eid)) {
                        found = ei;
                        break;
                    }
                }
                const eidx = found orelse blk: {
                    try ent_seqs.append(allocator, .{ .ent_id = eid });
                    break :blk ent_seqs.items.len - 1;
                };
                var rb: [4]u8 = @splat(' ');
                const rl: usize = @min(mon.len, 4);
                @memcpy(rb[0..rl], mon[0..rl]);
                try ent_seqs.items[eidx].res.append(allocator, rb);
                try ent_seqs.items[eidx].lens.append(allocator, @intCast(rl));
            }
        }
    }

    // Map struct_asym (label_asym_id -> entity_id) to ChainSeq entries.
    // Also map label_asym_id -> auth_asym_id via _atom_site so PDB-auth chain lookups work cleanly.
    var label_to_auth = std.StringHashMap([]const u8).init(allocator);
    defer label_to_auth.deinit();
    if (block.findLoop("_atom_site.label_asym_id")) |alp| {
        const la_c = alp.findTag("_atom_site.label_asym_id");
        const aa_c = alp.findTag("_atom_site.auth_asym_id");
        if (la_c != null and aa_c != null) {
            for (0..alp.length()) |r| {
                const la = alp.val(r, la_c.?) orelse continue;
                const aa = alp.val(r, aa_c.?) orelse continue;
                if (!label_to_auth.contains(la)) {
                    try label_to_auth.put(la, aa);
                }
            }
        }
    }

    var seqs_list: std.ArrayListUnmanaged(ChainSeq) = .empty;
    errdefer {
        for (seqs_list.items) |*s| s.deinit(allocator);
        seqs_list.deinit(allocator);
    }
    if (block.findLoop("_struct_asym.id")) |lp| {
        const id_c = lp.findTag("_struct_asym.id");
        const ent_c = lp.findTag("_struct_asym.entity_id");
        if (id_c != null and ent_c != null) {
            for (0..lp.length()) |r| {
                const asym_lbl = lp.val(r, id_c.?) orelse continue;
                const asym = label_to_auth.get(asym_lbl) orelse asym_lbl;
                const eid = lp.val(r, ent_c.?) orelse continue;
                for (ent_seqs.items) |*e| {
                    if (std.mem.eql(u8, e.ent_id, eid) and e.res.items.len > 0) {
                        var cs = ChainSeq{
                            .residues = try allocator.dupe([4]u8, e.res.items),
                            .res_lens = try allocator.dupe(u8, e.lens.items),
                        };
                        const cl = @min(asym.len, 8);
                        @memcpy(cs.chain_id[0..cl], asym[0..cl]);
                        cs.chain_id_len = @intCast(cl);
                        try seqs_list.append(allocator, cs);
                        break;
                    }
                }
            }
        }
    } else if (block.findValue("_struct_asym.id")) |asym_lbl| {
        if (block.findValue("_struct_asym.entity_id")) |eid| {
            const asym = label_to_auth.get(asym_lbl) orelse asym_lbl;
            for (ent_seqs.items) |*e| {
                if (std.mem.eql(u8, e.ent_id, eid) and e.res.items.len > 0) {
                    var cs = ChainSeq{
                        .residues = try allocator.dupe([4]u8, e.res.items),
                        .res_lens = try allocator.dupe(u8, e.lens.items),
                    };
                    const cl = @min(asym.len, 8);
                    @memcpy(cs.chain_id[0..cl], asym[0..cl]);
                    cs.chain_id_len = @intCast(cl);
                    try seqs_list.append(allocator, cs);
                    break;
                }
            }
        }
    }

    // Parse _pdbx_struct_mod_residue if present
    var mods: std.ArrayListUnmanaged(ModResRecord) = .empty;
    errdefer mods.deinit(allocator);
    if (block.findLoop("_pdbx_struct_mod_residue.label_comp_id")) |lp| {
        const ch_c = lp.findTag("_pdbx_struct_mod_residue.auth_asym_id") orelse lp.findTag("_pdbx_struct_mod_residue.label_asym_id");
        const seq_c = lp.findTag("_pdbx_struct_mod_residue.auth_seq_id") orelse lp.findTag("_pdbx_struct_mod_residue.label_seq_id");
        const mod_c = lp.findTag("_pdbx_struct_mod_residue.label_comp_id");
        const par_c = lp.findTag("_pdbx_struct_mod_residue.parent_comp_id");
        if (ch_c != null and seq_c != null and mod_c != null and par_c != null) {
            for (0..lp.length()) |r| {
                const ch_raw = lp.val(r, ch_c.?) orelse continue;
                const ch = if (lp.findTag("_pdbx_struct_mod_residue.auth_asym_id") == null)
                    (label_to_auth.get(ch_raw) orelse ch_raw)
                else
                    ch_raw;
                const sq = lp.val(r, seq_c.?) orelse continue;
                const md = lp.val(r, mod_c.?) orelse continue;
                const pr = lp.val(r, par_c.?) orelse continue;
                const seq_n = std.fmt.parseInt(i32, sq, 10) catch continue;
                var rec = ModResRecord{ .res_seq = seq_n };
                const cl = @min(ch.len, 8);
                @memcpy(rec.chain_id[0..cl], ch[0..cl]);
                rec.chain_id_len = @intCast(cl);
                const ml = @min(md.len, 5);
                @memcpy(rec.mod_name[0..ml], md[0..ml]);
                rec.mod_len = @intCast(ml);
                const sl = @min(pr.len, 5);
                @memcpy(rec.std_name[0..sl], pr[0..sl]);
                rec.std_len = @intCast(sl);
                try mods.append(allocator, rec);
            }
        }
    }

    return .{
        .allocator = allocator,
        .sequences = try seqs_list.toOwnedSlice(allocator),
        .modres = try mods.toOwnedSlice(allocator),
    };
}

pub const MissingSpan = struct {
    /// Insert before this 0-based polymer residue index within the chain (`== chain_poly_len` means C-terminal tail).
    insert_before: usize,
    is_terminal: bool,
    /// Sequence indices `[seq_start..seq_end)` in `ChainSeq`.
    seq_start: usize,
    seq_end: usize,
};

/// Align observed polymer residue names `obs` (`len = M`) onto full SEQRES `seq` (`len = N`)
/// via semi-global 3-state Gotoh affine-gap alignment (free N/C-terminal missing tails in `obs`,
/// exact 3-state traceback `M`/`E`/`F`), returning all missing residue spans (`MissingSpan`).
pub fn findMissingSpans(
    allocator: Allocator,
    seq: *const ChainSeq,
    obs_names: []const []const u8,
) ![]MissingSpan {
    const N = seq.residues.len;
    const M = obs_names.len;
    if (N == 0 or M == 0) return try allocator.alloc(MissingSpan, 0);

    // Semi-global 3-state Gotoh affine-gap DP:
    //   match = +8, mismatch = -6, internal gap_open = -10, gap_ext = -1
    //   N-term and C-term missing tails in `obs` (gaps in `obs` at j=0 or j=M) are FREE (cost 0),
    //   preventing terminal residues from spuriously jumping into repeated residues in missing tails.
    const rows = N + 1;
    const cols = M + 1;
    const neg_inf: i32 = -1_000_000_000;
    const gap_open: i32 = -10;
    const gap_ext: i32 = -1;

    const M_dp = try allocator.alloc(i32, rows * cols);
    defer allocator.free(M_dp);
    const E_dp = try allocator.alloc(i32, rows * cols); // gap in obs (missing residue from seq, vertical)
    defer allocator.free(E_dp);
    const F_dp = try allocator.alloc(i32, rows * cols); // gap in seq (extra residue in obs, horizontal)
    defer allocator.free(F_dp);
    const tb_m = try allocator.alloc(u8, rows * cols); // 0=M, 1=E, 2=F
    defer allocator.free(tb_m);
    const tb_e = try allocator.alloc(u8, rows * cols); // 0=open from M, 1=extend E
    defer allocator.free(tb_e);
    const tb_f = try allocator.alloc(u8, rows * cols); // 0=open from M, 2=extend F
    defer allocator.free(tb_f);

    @memset(M_dp, neg_inf);
    @memset(E_dp, neg_inf);
    @memset(F_dp, neg_inf);
    @memset(tb_m, 0);
    @memset(tb_e, 0);
    @memset(tb_f, 0);

    M_dp[0] = 0;
    // Free N-terminal missing tail in obs (col j=0)
    for (1..rows) |i| {
        E_dp[i * cols + 0] = 0;
        tb_e[i * cols + 0] = if (i == 1) 0 else 1;
    }
    for (1..cols) |j| {
        F_dp[0 * cols + j] = gap_open + gap_ext * @as(i32, @intCast(j - 1));
        tb_f[0 * cols + j] = if (j == 1) 0 else 2;
    }

    for (1..rows) |i| {
        const s_raw = seq.resSlice(i - 1);
        const s_norm = templates.lookupSubstitution(s_raw) orelse s_raw;
        for (1..cols) |j| {
            const idx = i * cols + j;
            const up = (i - 1) * cols + j;
            const lf = i * cols + (j - 1);
            const dg = (i - 1) * cols + (j - 1);

            const o_raw = obs_names[j - 1];
            const o_norm = templates.lookupSubstitution(o_raw) orelse o_raw;
            const sc: i32 = if (std.mem.eql(u8, s_norm, o_norm)) 8 else -6;

            // E(i, j): gap in obs (missing residue from SEQRES)
            const e_open = M_dp[up] + gap_open;
            const e_ext = E_dp[up] + gap_ext;
            if (e_ext >= e_open) {
                E_dp[idx] = e_ext;
                tb_e[idx] = 1;
            } else {
                E_dp[idx] = e_open;
                tb_e[idx] = 0;
            }

            // F(i, j): gap in seq
            const f_open = M_dp[lf] + gap_open;
            const f_ext = F_dp[lf] + gap_ext;
            if (f_ext >= f_open) {
                F_dp[idx] = f_ext;
                tb_f[idx] = 2;
            } else {
                F_dp[idx] = f_open;
                tb_f[idx] = 0;
            }

            // M(i, j): match/mismatch
            var best_prev = M_dp[dg];
            var best_st: u8 = 0;
            if (E_dp[dg] > best_prev) {
                best_prev = E_dp[dg];
                best_st = 1;
            }
            if (F_dp[dg] > best_prev) {
                best_prev = F_dp[dg];
                best_st = 2;
            }
            M_dp[idx] = best_prev + sc;
            tb_m[idx] = best_st;
        }
    }

    // Semi-global ending: free C-terminal missing tail in `obs` -> pick best end row `best_i` at col `M`!
    var best_score: i32 = neg_inf;
    var best_i: usize = N;
    var state: u8 = 0;
    for (1..rows) |i| {
        const idx = i * cols + M;
        if (M_dp[idx] > best_score) {
            best_score = M_dp[idx];
            best_i = i;
            state = 0;
        }
        if (F_dp[idx] > best_score) {
            best_score = F_dp[idx];
            best_i = i;
            state = 2;
        }
    }
    // Also consider ending in E at (N, M) in case obs is empty-like
    if (E_dp[N * cols + M] > best_score) {
        best_score = E_dp[N * cols + M];
        best_i = N;
        state = 1;
    }

    // Backtrack from (best_i, M) using exact 3-state Gotoh traceback!
    const seq_to_obs = try allocator.alloc(?usize, N);
    defer allocator.free(seq_to_obs);
    @memset(seq_to_obs, null);
    var ci = best_i;
    var cj = M;
    while (ci > 0 or cj > 0) {
        const idx = ci * cols + cj;
        if (state == 0) {
            const prev_st = tb_m[idx];
            seq_to_obs[ci - 1] = cj - 1;
            ci -= 1;
            cj -= 1;
            state = prev_st;
        } else if (state == 1) {
            const prev_st = tb_e[idx];
            ci -= 1;
            state = prev_st;
        } else {
            const prev_st = tb_f[idx];
            cj -= 1;
            state = prev_st;
        }
    }

    var spans: std.ArrayListUnmanaged(MissingSpan) = .empty;
    errdefer spans.deinit(allocator);
    var pos: usize = 0;
    var next_obs: usize = 0;
    while (pos < N) {
        if (seq_to_obs[pos]) |oi| {
            next_obs = oi + 1;
            pos += 1;
        } else {
            const start = pos;
            while (pos < N and seq_to_obs[pos] == null) pos += 1;
            const is_term = (start == 0 or pos == N);
            try spans.append(allocator, .{
                .insert_before = next_obs,
                .is_terminal = is_term,
                .seq_start = start,
                .seq_end = pos,
            });
        }
    }
    return spans.toOwnedSlice(allocator);
}

test "parsePdbMetadata and findMissingSpans detect internal loop and terminal tails" {
    const allocator = std.testing.allocator;
    const pdb =
        \\SEQRES   1 A   10  ALA GLY SER THR VAL LEU ILE PHE TRP TYR
        \\MODRES 1ABC MSE A    5  MET  SELENOMETHIONINE
        \\
    ;
    var meta = try parsePdbMetadata(allocator, pdb);
    defer meta.deinit();
    try std.testing.expectEqual(@as(usize, 1), meta.sequences.len);
    try std.testing.expectEqualStrings("A", meta.sequences[0].chainSlice());
    try std.testing.expectEqual(@as(usize, 10), meta.sequences[0].residues.len);
    try std.testing.expectEqualStrings("MET", meta.findModResStd("A", 5, "MSE").?);

    // Observed structure missing N-term ALA (0) and internal VAL,LEU (4..6)
    const obs = [_][]const u8{ "GLY", "SER", "THR", "ILE", "PHE", "TRP", "TYR" };
    const spans = try findMissingSpans(allocator, &meta.sequences[0], &obs);
    defer allocator.free(spans);
    try std.testing.expectEqual(@as(usize, 2), spans.len);
    try std.testing.expect(spans[0].is_terminal);
    try std.testing.expectEqual(@as(usize, 0), spans[0].seq_start);
    try std.testing.expectEqual(@as(usize, 1), spans[0].seq_end);
    try std.testing.expect(!spans[1].is_terminal);
    try std.testing.expectEqual(@as(usize, 3), spans[1].insert_before);
    try std.testing.expectEqual(@as(usize, 4), spans[1].seq_start);
    try std.testing.expectEqual(@as(usize, 6), spans[1].seq_end);

    // Regression test: C-terminal missing tail containing repeated residues must stay a single terminal span
    const pdb2 =
        \\SEQRES   1 A   12  ALA GLY SER THR LYS VAL PRO ALA LYS ALA VAL GLN
        \\
    ;
    var meta2 = try parsePdbMetadata(allocator, pdb2);
    defer meta2.deinit();
    const obs2 = [_][]const u8{ "ALA", "GLY", "SER", "THR", "LYS", "VAL" };
    const spans2 = try findMissingSpans(allocator, &meta2.sequences[0], &obs2);
    defer allocator.free(spans2);
    try std.testing.expectEqual(@as(usize, 1), spans2.len);
    try std.testing.expect(spans2[0].is_terminal);
    try std.testing.expectEqual(@as(usize, 6), spans2[0].seq_start);
    try std.testing.expectEqual(@as(usize, 12), spans2[0].seq_end);
}
