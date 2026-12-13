# Diode_of_Rowers — save beside start.sh and keep src/Makefile.
.DEFAULT_GOAL := all
.PHONY: all build eigen test smoke clean
EIGEN_URL := https://gitlab.com/libeigen/eigen/-/archive/3.4.0/eigen-3.4.0.tar.gz
EIGEN_SHA256 := 8586084f71f9bde545ee7fa6d00288b264a2b7ac3607b974e54d13e7162c1c72

all: build
build: core/engine.so eigen
	$(MAKE) -C src

# Fetch once. Only expose the headers after checksum verification and extraction.
eigen: vendor/eigen3/Eigen/Dense

vendor/eigen3/Eigen/Dense:
	@set -eu; \
	mkdir -p vendor; \
	if [ ! -f vendor/.gitignore ]; then printf '%s\n' '/eigen3/' '/.fetch-*' > vendor/.gitignore; fi; \
	tmp=$$(mktemp -d vendor/.fetch-XXXXXX); \
	trap 'rm -rf "$$tmp"' EXIT; \
	echo 'Downloading Eigen 3.4.0 ...'; \
	curl -fsSL --retry 3 --connect-timeout 20 '$(EIGEN_URL)' -o "$$tmp/eigen.tar.gz"; \
	python3 -c 'import hashlib,sys; sys.exit(0 if hashlib.sha256(open(sys.argv[1],"rb").read()).hexdigest()==sys.argv[2] else "Eigen checksum mismatch")' "$$tmp/eigen.tar.gz" '$(EIGEN_SHA256)'; \
	tar -xzf "$$tmp/eigen.tar.gz" -C "$$tmp" eigen-3.4.0/Eigen eigen-3.4.0/COPYING.MPL2; \
	test -s "$$tmp/eigen-3.4.0/Eigen/Dense"; \
	if [ -e vendor/eigen3 ]; then echo 'Incomplete vendor/eigen3. Move it aside and retry.' >&2; exit 1; fi; \
	mv "$$tmp/eigen-3.4.0" vendor/eigen3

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
