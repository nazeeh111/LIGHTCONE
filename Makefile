CXX ?= c++
CPPFLAGS += -Iinclude
CXXFLAGS ?= -O3 -std=c++20 -Wall -Wextra -Wpedantic -fPIC -pthread
PYTHON ?= python3
ifeq ($(shell uname -s),Darwin)
LIBS += -framework Accelerate
endif

all: build/liblightcone.so
build:
	mkdir -p build
build/liblightcone.so: src/pivots.cpp include/lightcone/pivots.hpp include/lightcone/family.hpp include/lightcone/c_api.h | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -shared src/pivots.cpp -o $@ $(LIBS)
test: all
	$(PYTHON) -m pytest -q
.PHONY: all test

ifeq ($(shell uname -s),Darwin)
all: build/meter.dylib
build/meter.dylib: src/meter.mm | build
	$(CXX) -std=c++20 -O2 -dynamiclib -fobjc-arc -framework Foundation -framework Metal $< -o $@
endif

all: build/defect.so
build/defect.so: src/defect.cpp | build
	$(CXX) $(CXXFLAGS) -fno-fast-math -shared $< -o $@

all: build/relax.so
build/relax.so: src/relax.cpp include/lightcone/relax.hpp | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -shared src/relax.cpp -o $@

ifeq ($(shell uname -s),Darwin)
all: build/metal.dylib
build/metal.dylib: src/metal.mm | build
	$(CXX) -std=c++20 -O3 -dynamiclib -fobjc-arc -framework Foundation -framework Metal $< -o $@
build/check-metal: tests/metal_check.cpp include/lightcone/relax.hpp build/metal.dylib
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< build/metal.dylib -o $@
endif

all: build/wave.so
build/wave.so: src/wave.cpp include/lightcone/wave.hpp | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -shared src/wave.cpp -o $@
all: build/product.so
build/product.so: src/product.cpp | build
	$(CXX) $(CXXFLAGS) -fno-fast-math -ffp-contract=off -shared $< -o $@

build/native: examples/native.cpp include/lightcone/pivots.hpp include/lightcone/wave.hpp | build
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $< -o $@ $(LIBS)
native-test: build/native
	./build/native
.PHONY: native-test
