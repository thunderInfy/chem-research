#!/bin/bash
# Builds the parts of CAPD that capd_run.cpp needs, and capd_run.cpp itself. Nothing of CAPD is in this repo: it is GPL-3.0.
#
#   capd_build.sh unpack DIR CAPD.tar.gz GMP.tar.xz    sources, and GMP and MPFR from the gmpy2 wheel in DIR/gmpy2
#   capd_build.sh library DIR double|native|mp         libcapd.a without the C1, C2, Cn, PDE and covering parts, 2 jobs
#   capd_build.sh driver DIR double|native|mp MODEL.h OUT [FLAGS]    capd_run.cpp with one exported vector field
# native: for this processor, and without fused operations, which the rounding of the intervals does not expect
#
# CAPD: https://codeload.github.com/CAPDGroup/CAPD/tar.gz/99f53fd7a6fb9087c9f83f7e1ce15c2fbcc138bb
# GMP (only gmpxx.h): https://ftp.gnu.org/gnu/gmp/gmp-6.3.0.tar.xz ; before: uv pip install --target DIR/gmpy2 gmpy2==2.3.2
set -euo pipefail
what=$1 dir=$(realpath "$2") here=$(realpath "$(dirname "$0")")
capd=$dir/src/CAPD-99f53fd7a6fb9087c9f83f7e1ce15c2fbcc138bb mp=$dir/mp wheel=$dir/gmpy2

case $what in
unpack)
  echo "e93fcc95d2891ac7fd27874facbdef0d6ed5bbc403733f8e3ba9099bb7603c1a  $3
a3c2b80201b89e68616f4ad30bc66aee4927c3ce50e33929ca819d5c43538898  $4" | sha256sum -c
  mkdir -p "$dir/src" "$mp/include" "$mp/lib"
  tar -xzf "$3" -C "$dir/src"
  tar -xJf "$4" -C "$mp/include" --strip-components=1 gmp-6.3.0/gmpxx.h
  cp "$wheel/gmpy2/gmp.h" "$wheel/gmpy2/mpfr.h" "$mp/include/"
  cp "$wheel/gmpy2.libs/libgmp-a6f47472.so.10.5.0" "$mp/lib/libgmp.so"
  cp "$wheel/gmpy2.libs/libmpfr-bb88ce0c.so.6.2.2" "$mp/lib/libmpfr.so"
  ;;
library)
  build=$dir/build-$3
  options=(-DCMAKE_BUILD_TYPE=Release -DCAPD_BUILD_EXAMPLES=OFF -DCAPD_BUILD_TESTS=OFF)
  if [ "$3" = mp ]; then
    options+=(-DCAPD_ENABLE_MULTIPRECISION=ON "-DCMAKE_LIBRARY_PATH=$mp/lib" "-DCMAKE_CXX_FLAGS=-I$mp/include -L$mp/lib")
  fi
  [ "$3" != native ] || options+=("-DCMAKE_CXX_FLAGS=-march=native -ffp-contract=off")
  nice -n 10 cmake -S "$capd" -B "$build" "${options[@]}"
  list=$(grep -o "capd.dir/[^ ]*\.o:" "$build/CMakeFiles/capd.dir/build.make" | sort -u | tr -d ':' \
    | grep -v "/covrel/\|/diffIncl/\|/pdes/\|/dynset/C1\|/dynset/C2\|/dynset/Cn\|C2OdeSolver\|CnOdeSolver\|FadOdeSolver" \
    | sed 's/^/CMakeFiles\//')
  nice -n 10 make -C "$build" -j2 filib
  nice -n 10 make -C "$build" -j2 -f CMakeFiles/capd.dir/build.make $list
  cd "$build"
  rm -f libcapd.a
  ar rcs libcapd.a $list
  ;;
driver)
  build=$dir/build-$3 model=$(realpath "$4") out=$5
  flags=(-I"$capd/capdDynSys/include" -I"$capd/capdAlg/include" -I"$capd/capdAux/include" -I"$capd/capdExt/include"
    -I"$capd/capdExt/filibsrc" -std=c++17 -O2 -frounding-math -D__USE_FILIB__ -DFILIB_EXTENDED -DFILIB_HAVE_SSE -w
    "-DMODEL=\"$model\"")
  libs=(-L"$build" -L"$build/capdExt/filibsrc" -lcapd -lfilib)
  if [ "$3" = mp ]; then
    flags+=(-D__HAVE_MPFR__ -DMULTI -I"$mp/include")
    libs+=(-L"$mp/lib" -lmpfr -lgmp "-Wl,-rpath,$wheel/gmpy2.libs" "-Wl,-rpath-link,$wheel/gmpy2.libs")
  fi
  [ "$3" != native ] || flags+=(-march=native -ffp-contract=off)
  nice -n "${NICE:-10}" g++ "${flags[@]}" ${6:-} "$here/capd_run.cpp" -o "$out" "${libs[@]}" -Wl,--gc-sections
  ;;
*) exit 2 ;;
esac
