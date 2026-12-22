const std = @import("std");

pub fn build(b: *std.Build) void {
    const target = b.standardTargetOptions(.{});
    const optimize = b.standardOptimizeOption(.{});

    const with_propka = b.option(
        bool,
        "propka",
        "Enable PROPKA 3.5.1 pKa engine via zhyd/zpropka (LGPL-2.1; default off)",
    ) orelse false;

    const options = b.addOptions();
    options.addOption([]const u8, "version", "0.1.0");
    options.addOption(bool, "propka", with_propka);
    const options_mod = options.createModule();

    const zhyd_dep = b.dependency("zhyd", .{
        .target = target,
        .optimize = optimize,
        .propka = with_propka,
    });
    const zhyd_mod = zhyd_dep.module("zhyd");

    const zchem_dep = b.dependency("zchem", .{
        .target = target,
        .optimize = optimize,
    });
    const zchem_mod = zchem_dep.module("zchem");

    const lib = b.addModule("zfixer", .{
        .root_source_file = b.path("src/root.zig"),
        .target = target,
        .optimize = optimize,
        .imports = &.{
            .{ .name = "zhyd", .module = zhyd_mod },
            .{ .name = "zchem", .module = zchem_mod },
            .{ .name = "build_options", .module = options_mod },
        },
    });

    const exe = b.addExecutable(.{
        .name = "zfixer",
        .root_module = b.createModule(.{
            .root_source_file = b.path("src/main.zig"),
            .target = target,
            .optimize = optimize,
            .imports = &.{
                .{ .name = "zfixer", .module = lib },
                .{ .name = "zhyd", .module = zhyd_mod },
                .{ .name = "zchem", .module = zchem_mod },
                .{ .name = "build_options", .module = options_mod },
            },
        }),
    });
    b.installArtifact(exe);

    const run_cmd = b.addRunArtifact(exe);
    run_cmd.step.dependOn(b.getInstallStep());
    run_cmd.addPassthruArgs();
    b.step("run", "Run zfixer").dependOn(&run_cmd.step);

    const test_step = b.step("test", "Run unit tests");
    const lib_tests = b.addTest(.{ .root_module = lib });
    test_step.dependOn(&b.addRunArtifact(lib_tests).step);
    test_step.dependOn(&exe.step);
}
