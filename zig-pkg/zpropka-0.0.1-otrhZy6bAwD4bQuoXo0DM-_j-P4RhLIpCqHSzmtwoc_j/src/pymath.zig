//! Support code for the PROPKA 3.5.1 port (LGPL-2.1): Python-compatible math
//! and formatting primitives.
//!
//! PROPKA is written in Python, whose `math` module calls the platform C
//! library (libm). To reproduce PROPKA bit-for-bit on the same platform, the
//! transcendental functions here call libm directly instead of Zig's own
//! implementations. Formatting and rounding helpers reproduce CPython's
//! correctly rounded, round-half-even semantics for `round(x, n)` and
//! `'{:.nf}'.format(x)`.

const std = @import("std");

extern "c" fn cos(x: f64) f64;
extern "c" fn sin(x: f64) f64;
extern "c" fn acos(x: f64) f64;
extern "c" fn asin(x: f64) f64;
extern "c" fn pow(x: f64, y: f64) f64;
extern "c" fn log10(x: f64) f64;

pub fn pyCos(x: f64) f64 {
    return cos(x);
}
pub fn pySin(x: f64) f64 {
    return sin(x);
}
pub fn pyAcos(x: f64) f64 {
    return acos(x);
}
pub fn pyAsin(x: f64) f64 {
    return asin(x);
}
/// Python `x ** y` / `math.pow(x, y)` for floats.
pub fn pyPow(x: f64, y: f64) f64 {
    return pow(x, y);
}
pub fn pyLog10(x: f64) f64 {
    return log10(x);
}
/// Python `math.sqrt` (IEEE-754 correctly rounded on all platforms).
pub fn pySqrt(x: f64) f64 {
    return @sqrt(x);
}
/// Python `math.radians`: `x * (pi / 180.0)`.
pub fn pyRadians(x: f64) f64 {
    const deg_to_rad: f64 = std.math.pi / 180.0;
    return x * deg_to_rad;
}

fn pow10F128(n: u32) f128 {
    var r: f128 = 1.0;
    var i: u32 = 0;
    while (i < n) : (i += 1) r *= 10.0;
    return r;
}

/// Round a non-negative exact value `m` (f128) to the nearest integer,
/// ties to even.
fn roundHalfEvenF128(m: f128) f128 {
    const fl = @floor(m);
    const d = m - fl;
    if (d > 0.5) return fl + 1.0;
    if (d < 0.5) return fl;
    // exact tie
    const half = fl / 2.0;
    if (@floor(half) == half) return fl;
    return fl + 1.0;
}

/// Scaled, correctly rounded magnitude: round_half_even(|x| * 10^ndigits).
/// The product is exact in f128 for every finite f64 and ndigits <= 6.
fn scaledRounded(x: f64, ndigits: u32) u128 {
    const ax: f128 = @abs(@as(f128, x));
    const m = ax * pow10F128(ndigits);
    return @intFromFloat(roundHalfEvenF128(m));
}

/// Python 3 `round(x, ndigits)` for floats (correctly rounded, half-even on
/// the exact binary value).
pub fn pyRound(x: f64, ndigits: u32) f64 {
    if (!std.math.isFinite(x)) return x;
    const k = scaledRounded(x, ndigits);
    var p: f64 = 1.0;
    var i: u32 = 0;
    while (i < ndigits) : (i += 1) p *= 10.0;
    // k is small enough (< 2^53) for coordinates; k / 10^n is then a single
    // correctly rounded operation, matching strtod of the decimal string.
    const kf: f64 = @floatFromInt(k);
    const r = kf / p;
    return if (std.math.signbit(x)) -r else r;
}

/// Format `x` like Python `'{:.<prec>f}'.format(x)` (no padding) into `buf`.
pub fn fixed(buf: []u8, x: f64, prec: u32) []const u8 {
    if (std.math.isNan(x)) return std.fmt.bufPrint(buf, "nan", .{}) catch unreachable;
    if (std.math.isInf(x)) {
        return std.fmt.bufPrint(buf, "{s}", .{if (x < 0) "-inf" else "inf"}) catch unreachable;
    }
    const k = scaledRounded(x, prec);
    var p: u128 = 1;
    var i: u32 = 0;
    while (i < prec) : (i += 1) p *= 10;
    const int_part = k / p;
    const frac = k % p;
    const sign: []const u8 = if (std.math.signbit(x)) "-" else "";
    if (prec == 0) return std.fmt.bufPrint(buf, "{s}{d}", .{ sign, int_part }) catch unreachable;
    return std.fmt.bufPrint(buf, "{s}{d}.{d:0>[3]}", .{ sign, int_part, frac, prec }) catch unreachable;
}

/// Write `s` right-aligned in a field of `width` (Python `{:>w}`).
pub fn padLeft(w: *std.Io.Writer, s: []const u8, width: usize) !void {
    if (s.len < width) try w.splatByteAll(' ', width - s.len);
    try w.writeAll(s);
}

/// Write `s` left-aligned in a field of `width` (Python `{:<w}`).
pub fn padRight(w: *std.Io.Writer, s: []const u8, width: usize) !void {
    try w.writeAll(s);
    if (s.len < width) try w.splatByteAll(' ', width - s.len);
}

/// Python `'{:>w.pf}'.format(x)`.
pub fn writeFixed(w: *std.Io.Writer, x: f64, width: usize, prec: u32) !void {
    var buf: [64]u8 = undefined;
    try padLeft(w, fixed(&buf, x, prec), width);
}

/// Python `'{:>wd}'.format(n)`.
pub fn writeInt(w: *std.Io.Writer, n: i64, width: usize) !void {
    var buf: [32]u8 = undefined;
    const s = std.fmt.bufPrint(&buf, "{d}", .{n}) catch unreachable;
    try padLeft(w, s, width);
}

/// Python `float(s)`: parse a decimal float literal after stripping
/// surrounding whitespace.
pub fn parseFloat(s: []const u8) !f64 {
    return std.fmt.parseFloat(f64, std.mem.trim(u8, s, " \t\r\n\x0b\x0c"));
}

/// Python `int(s)` for a base-10 integer literal (surrounding whitespace and
/// an optional sign allowed).
pub fn parseInt(s: []const u8) !i64 {
    const t = std.mem.trim(u8, s, " \t\r\n\x0b\x0c");
    if (t.len > 0 and t[0] == '+') return std.fmt.parseInt(i64, t[1..], 10);
    return std.fmt.parseInt(i64, t, 10);
}

/// Python `str.strip()` for ASCII whitespace.
pub fn strip(s: []const u8) []const u8 {
    return std.mem.trim(u8, s, " \t\r\n\x0b\x0c");
}

/// Python slicing `s[a:b]` with clamping.
pub fn slice(s: []const u8, a: usize, b: usize) []const u8 {
    const lo = @min(a, s.len);
    const hi = @min(b, s.len);
    if (hi <= lo) return s[lo..lo];
    return s[lo..hi];
}

test "fixed formatting matches Python" {
    var buf: [64]u8 = undefined;
    try std.testing.expectEqualStrings("2.67", fixed(&buf, 2.675, 2)); // 2.675 is 2.67499999...
    try std.testing.expectEqualStrings("0.12", fixed(&buf, 0.125, 2)); // exact tie -> even
    try std.testing.expectEqualStrings("0.38", fixed(&buf, 0.375, 2));
    try std.testing.expectEqualStrings("-0.00", fixed(&buf, -0.001, 2));
    try std.testing.expectEqualStrings("12.80", fixed(&buf, 12.8, 2));
    try std.testing.expectEqualStrings("100.0", fixed(&buf, 99.99, 1));
}

test "pyRound matches Python" {
    try std.testing.expectEqual(@as(f64, 1.234), pyRound(1.2345, 3)); // 1.2345 < tie
    try std.testing.expectEqual(@as(f64, -3.142), pyRound(-3.14159, 3));
    try std.testing.expectEqual(@as(f64, 2.5), pyRound(2.5, 3));
}
