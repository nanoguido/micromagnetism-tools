# Single environment to build and run mumax3 on iffslurm.
# Usage: source ~/micromagnetism/env.sh
MM_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export MM_ROOT

# Toolchain isolated inside micromagnetism/
export GOROOT="$MM_ROOT/toolchain/go"
export GOPATH="$MM_ROOT/toolchain/gopath"
export GOMODCACHE="$GOPATH/pkg/mod"
export GOFLAGS="-modcacherw"
export GOTOOLCHAIN=local

# CUDA 12.9 (highest version supported by mumax3) and RTX 2080 Ti -> compute capability 7.5
export CUDA_VER=12.9
export CUDA_HOME=/opt/cuda-12.9.0
export CUDA_CC=75

# The default environment loads Intel oneAPI (CC=icx); cgo and nvcc need gcc.
export CC=/usr/bin/gcc
export CXX=/usr/bin/g++
export CGO_CFLAGS="-I$CUDA_HOME/include"
export CGO_LDFLAGS="-L$CUDA_HOME/lib64 -L$CUDA_HOME/lib64/stubs"

export PATH="$GOROOT/bin:$CUDA_HOME/bin:$PATH"
export LD_LIBRARY_PATH="$CUDA_HOME/lib64${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
