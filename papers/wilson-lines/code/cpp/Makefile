# Compiles the three C++ programs into code/cpp/build:
#   make -C code/cpp
CXX ?= c++
CXXFLAGS ?= -O3 -march=native
BUILD = build

all: $(BUILD)/librandom_model.so $(BUILD)/dimer_sampler $(BUILD)/state_vector

$(BUILD)/librandom_model.so: random_model.cpp
	@mkdir -p $(BUILD)
	$(CXX) $(CXXFLAGS) -std=c++17 -shared -fPIC $< -o $@

$(BUILD)/dimer_sampler: dimer_sampler.cpp
	@mkdir -p $(BUILD)
	$(CXX) $(CXXFLAGS) -std=c++17 -pthread $< -o $@

# Single precision, as for the shipped data.
$(BUILD)/state_vector: state_vector.cpp
	@mkdir -p $(BUILD)
	$(CXX) $(CXXFLAGS) -DREAL=float -std=c++17 -pthread $< -o $@

clean:
	rm -rf $(BUILD)

.PHONY: all clean
