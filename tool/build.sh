#!/bin/sh
# Compiles FrameWeaver from source into ./bin (offline; needs only a C++17 compiler).
set -eu
cd "$(dirname "$0")"
PATH="/opt/nbb-agent-env/bin:$PATH"
export PATH
CXX=${CXX:-g++}
mkdir -p bin
compile() {
    "$CXX" -std=c++17 -O3 -fno-math-errno -Wall -Wextra -pthread "$@" -o bin/frameweaver.tmp src/*.cpp
}
# a static C++ runtime makes the binary independent of the environment; not every compiler ships one
compile -static-libstdc++ -static-libgcc || compile
mv -f bin/frameweaver.tmp bin/frameweaver
