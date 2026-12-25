CXX ?= c++
NVCC ?= nvcc
ARCH ?= sm_80
CXXFLAGS ?= -O2 -std=c++17 -Wall -Wextra -Werror
.PHONY: all host host-test bench cuda metal clean
all: host
host: certicom_emulator
certicom_emulator: emulator.cpp arithmetic.h wire.hpp
	$(CXX) $(CXXFLAGS) emulator.cpp -o $@
host-test: arithmetic_test
	./arithmetic_test
arithmetic_test: arithmetic_test.cpp arithmetic.h
	$(CXX) $(CXXFLAGS) arithmetic_test.cpp -o $@
bench: arithmetic_bench
	./arithmetic_bench 20000
arithmetic_bench: arithmetic_bench.cpp arithmetic.h
	$(CXX) $(CXXFLAGS) arithmetic_bench.cpp -o $@
cuda: certicom_cuda
certicom_cuda: cuda.cu kernels.cu arithmetic.h wire.hpp
	$(NVCC) -O2 -std=c++17 -arch=$(ARCH) cuda.cu -o $@
metal: certicom_metal certicom.metallib
certicom.air: kernels.metal arithmetic.h
	xcrun -sdk macosx metal -std=metal3.0 -I. -c kernels.metal -o $@
certicom.metallib: certicom.air
	xcrun -sdk macosx metallib $< -o $@
certicom_metal: metal.mm arithmetic.h wire.hpp
	xcrun clang++ $(CXXFLAGS) -fobjc-arc -framework Foundation -framework Metal metal.mm -o $@
clean:
	rm -f certicom_emulator certicom_cuda certicom_metal certicom.air certicom.metallib \
		arithmetic_test arithmetic_bench
