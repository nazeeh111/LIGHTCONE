CXX ?= c++
CC ?= cc
PYTHON ?= python3
SWIFTC ?= swiftc
CPPFLAGS += -Iinclude
CXXFLAGS ?= -O3
NATIVE_FLAGS = $(CPPFLAGS) $(CXXFLAGS) -std=c++20 -Wall -Wextra -Wpedantic -fPIC -pthread
CHECK_FLAGS = $(NATIVE_FLAGS) -fno-fast-math -ffp-contract=off
ENGINE = build/liblightcone.so build/relax.so build/wave.so build/spin.so build/yee.so
VERIFIERS = build/defect.so build/product.so
ifeq ($(shell uname -s),Darwin)
LIBS += -framework Accelerate
ENGINE += build/meter.dylib build/metal.dylib
OBJC_FLAGS = -std=c++20 -O3 -dynamiclib -fobjc-arc -framework Foundation -framework Metal
else
RPATH = -Wl,-rpath,'$$ORIGIN'
endif

.PHONY: all engine test native-test swift-test web-test proofs check wheel lab sdist check-spectra check-instrument
all: engine $(VERIFIERS)
engine: $(ENGINE)

build:
	mkdir -p build

build/liblightcone.so: src/pivots.cpp include/lightcone/pivots.hpp include/lightcone/family.hpp include/lightcone/spectrum.hpp include/lightcone/c_api.h | build
	$(CXX) $(NATIVE_FLAGS) -shared $< -o $@ $(LIBS)

build/relax.so: src/relax.cpp include/lightcone/relax.hpp | build
	$(CXX) $(NATIVE_FLAGS) -shared $< -o $@

build/wave.so: src/wave.cpp include/lightcone/wave.hpp | build
	$(CXX) $(NATIVE_FLAGS) -shared $< -o $@

build/spin.so: src/spin.cpp include/lightcone/spin.hpp include/lightcone/spin_orbits.hpp | build
	$(CXX) $(CHECK_FLAGS) -shared $< -o $@

build/yee.so: src/yee.cpp | build
	$(CXX) $(CHECK_FLAGS) -shared $< -o $@

build/defect.so: src/defect.cpp | build
	$(CXX) $(CHECK_FLAGS) -shared $< -o $@

build/product.so: src/product.cpp | build
	$(CXX) $(CHECK_FLAGS) -shared $< -o $@

ifeq ($(shell uname -s),Darwin)
build/meter.dylib: src/meter.mm | build
	$(CXX) $(OBJC_FLAGS) $< -o $@

build/metal.dylib: src/metal.mm | build
	$(CXX) $(OBJC_FLAGS) $< -o $@

build/check-metal: tests/metal_check.cpp include/lightcone/relax.hpp build/metal.dylib
	$(CXX) $(NATIVE_FLAGS) $< build/metal.dylib -o $@
endif

build/native: examples/native.cpp include/lightcone/pivots.hpp include/lightcone/wave.hpp | build
	$(CXX) $(NATIVE_FLAGS) $< -o $@ $(LIBS)

build/abi: tests/abi.c build/liblightcone.so
	$(CC) $(CPPFLAGS) -std=c11 -Wall -Wextra $< build/liblightcone.so $(RPATH) -lm -o $@

build/swift-demo: examples/native.swift include/lightcone/c_api.h include/lightcone/module.modulemap build/liblightcone.so
	$(SWIFTC) -module-cache-path build/SwiftModules -Iinclude/lightcone $< build/liblightcone.so -o $@

native-test: build/native build/abi
	./build/native
	./build/abi

swift-test: build/swift-demo
	./build/swift-demo

web-test:
	node tests/lab-program.cjs
	node tests/experiments.cjs
	node tests/experiments.cjs --export | PYTHONPATH=. $(PYTHON) -B tests/check_experiments.py
	node tests/experiments.cjs --cutoffs | PYTHONPATH=. $(PYTHON) -B tests/check_cutoffs.py
	node tests/browser-solver.cjs
	node tests/cooling.cjs
	node tests/cooling.cjs --export | PYTHONPATH=. $(PYTHON) -B tests/check_exports.py

test: all
	$(PYTHON) -B tools/audit_results.py
	$(PYTHON) -B -m pytest -q

proofs:
	sh proofs/check.sh

check-instrument:
	$(PYTHON) -B tools/audit_instrument.py

check-spectra:
	$(PYTHON) -B tools/audit_spectra.py

check: native-test test web-test proofs

wheel: engine
	$(PYTHON) -B tools/binary_wheel.py

lab:
	$(PYTHON) -B tools/standalone.py

sdist:
	$(PYTHON) -B tools/binary_wheel.py --sdist
