#!/usr/bin/env python3
"""
SCons build system for linopt optimization framework
Author: AI Assistant
"""

import os
import platform

# Environment setup
env = Environment()

# Detect if we're in WSL/Linux
is_wsl = platform.system() == "Linux"

# Compiler settings
env['CC'] = 'gcc'
env['CXX'] = 'g++'
env['CCFLAGS'] = '-g -O3 -pthread -std=c++11 -Wall -DLRS_QUIET'
env['CPPPATH'] = ['./lib', './lrslib-071', './src']

# Libraries
env['LIBS'] = ['gmp']

# Directories
libdir = 'lib'
bindir = 'bin'
srcdir = 'src'
lrsdir = 'lrslib-071'
testdir = 'test'

# Ensure directories exist
for dir in [libdir, bindir]:
    if not os.path.exists(dir):
        os.makedirs(dir)

# LRS library objects
lrs_sources = [
    os.path.join(lrsdir, 'lrslib.c'),
    os.path.join(lrsdir, 'lrsdriver.c'),
    os.path.join(lrsdir, 'lrsgmp.c')
]

lrs_objects = []
for source in lrs_sources:
    obj = env.Object(source, CCFLAGS=env['CCFLAGS'] + ' -DGMP')
    lrs_objects.append(obj)

# Core library sources
core_sources = [
    os.path.join(srcdir, 'base.cpp'),
    os.path.join(srcdir, 'util.cpp'),
    os.path.join(srcdir, 'kvp.cpp'),
    os.path.join(srcdir, 'vec.cpp'),
    os.path.join(srcdir, 'mat.cpp'),
    os.path.join(srcdir, 'polytope.cpp'),
    os.path.join(srcdir, 'optim.cpp'),
    os.path.join(srcdir, 'redund.cpp'),
    os.path.join(srcdir, 'mapper.cpp')
]

core_objects = []
for source in core_sources:
    if 'mat.cpp' in source or 'base.cpp' in source:
        # These need GMP support
        obj = env.Object(source, CCFLAGS=env['CCFLAGS'] + ' -DGMP')
    else:
        obj = env.Object(source)
    core_objects.append(obj)

# Utility programs
f2r_program = env.Program(
    os.path.join(bindir, 'f2r'),
    os.path.join(srcdir, 'f2r.c'),
    CCFLAGS=env['CCFLAGS'] + ' -DGMP',
    LIBS=env['LIBS']
)

# Test programs
test_sources = [
    os.path.join(testdir, 'vec_unit_test.cpp'),
    os.path.join(testdir, 'mat_unit_test.cpp'),
    os.path.join(testdir, 'kvp_unit_test.cpp'),
    os.path.join(testdir, 'optim_unit_test.cpp')
]

test_programs = []
for test_source in test_sources:
    test_name = os.path.splitext(os.path.basename(test_source))[0]
    test_program = env.Program(
        os.path.join(bindir, test_name),
        test_source,
        core_objects + lrs_objects,
        CCFLAGS=env['CCFLAGS'] + ' -DGMP',
        LIBS=env['LIBS']
    )
    test_programs.append(test_program)

# Default target
Default(f2r_program + test_programs)

# Clean target
Clean('.', [bindir, libdir])

# Test target


def run_tests(target, source, env):
    import subprocess
    import sys

    print("Running tests...")
    for test_prog in test_programs:
        test_path = str(test_prog[0])
        print(f"Running {test_path}...")
        try:
            result = subprocess.run(test_path, capture_output=True, text=True)
            if result.returncode == 0:
                print(f"✓ {os.path.basename(test_path)} passed")
            else:
                print(f"✗ {os.path.basename(test_path)} failed")
                print(result.stderr)
        except Exception as e:
            print(f"✗ {os.path.basename(test_path)} error: {e}")


test_action = Action(run_tests, "Running tests...")
env.Command('test', test_programs, test_action)

# Help
Help("""
LinOpt Build System (SCons)

Targets:
    all (default) - Build all programs and tests
    test         - Build and run all tests
    clean        - Remove all build artifacts

Usage:
    scons        - Build everything
    scons test   - Build and run tests
    scons clean  - Clean build artifacts
    scons -j4    - Build with 4 parallel jobs
""")
