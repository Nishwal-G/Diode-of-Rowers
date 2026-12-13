.PHONY: all build test smoke clean
all: build
build: core/engine.so
	$(MAKE) -C src
core/engine.so: core/engine.cpp
	$(CXX) -std=c++17 -O3 -shared -fPIC $< -o $@
test: build
	bash run.sh test
smoke: build
	bash run.sh all --smoke
	python3 verify_results.py results/smoke
clean:
	$(MAKE) -C src clean
	rm -f core/engine.so
