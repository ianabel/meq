#!/usr/bin/env bash
# Puts the GitHub runner image's gmsh in front of a local run, to reproduce a
# runner-only red on the development machine.
#
#   tools/ci/image-gmsh.sh <dir>             # download and unpack, once
#   <dir>/env.sh ctest -R '^Name$' ...       # run with the image's gmsh
#
# A DIAGNOSIS TOOL, NOT USED BY CI. The ubuntu-26.04 image installs the
# amd64v3 builds (x86-64-v3: AVX2 and FMA) of libgmsh 4.14 and OCCT 7.9, and
# from the same arguments they make a different mesh than the baseline builds
# the development machine's gmsh does (tests/known-red.txt's runner-only
# section; TODO, "Runner-only reds"). Each of the two alone moves the mesh.
# This unpacks the image's builds, and python3-gmsh 4.14's module to load
# them, under <dir> and writes <dir>/env.sh, which runs a command with them
# first on PYTHONPATH and LD_LIBRARY_PATH. MEQ and MFEM are unchanged.
#
# TWO TRAPS. A ctest whose ENVIRONMENT sets PYTHONPATH (the Python tests)
# replaces env.sh's, so run its command by hand with the PYTHONPATH extended.
# And meq-run keeps a mesh whose .meq-mesh stamp is current, so delete a
# test's *.msh and *.msh.meq-mesh under tests/output/<test> first, or the run
# reads the mesh the last gmsh made.

set -euo pipefail

if [[ $# -ne 1 ]]; then
	echo "usage: $0 <dir>" >&2
	exit 2
fi
dir=$(mkdir -p "$1" && cd "$1" && pwd)
root="$dir/root"
mkdir -p "$dir/debs" "$root"

archive=http://archive.ubuntu.com/ubuntu/pool
gmsh=4.14.0+ds1-1build4
occt=7.9.2+dfsg-4
debs=(
	"universe/g/gmsh/libgmsh4.14_${gmsh}_amd64v3.deb"
	"universe/g/gmsh/python3-gmsh_${gmsh}_all.deb"
	# libgmsh's two libraries the development machine lacks; neither meshes.
	"main/libj/libjpeg-turbo/libjpeg-turbo8_2.1.5-4ubuntu4_amd64.deb"
	"universe/f/freeglut/libglut3.12_3.4.0-6_amd64.deb"
)
for part in foundation modeling-data modeling-algorithms data-exchange ocaf visualization; do
	debs+=("universe/o/opencascade/libocct-${part}-7.9_${occt}_amd64v3.deb")
done

for deb in "${debs[@]}"; do
	file="$dir/debs/$(basename "$deb")"
	[[ -s $file ]] || curl -fsSL --retry 3 --max-time 300 -o "$file" "$archive/$deb"
	dpkg-deb -x "$file" "$root"
done

lib="$root/usr/lib/x86_64-linux-gnu"
python="$root/usr/lib/python3/dist-packages"
# gmsh.py looks beside itself before the loader's path, which would find the
# machine's own libgmsh first.
ln -sf "$lib/libgmsh.so.4.14" "$python/libgmsh.so.4.14"
if LD_LIBRARY_PATH="$lib" ldd "$lib/libgmsh.so.4.14" | grep 'not found'; then
	echo "$0: the image's libgmsh needs the libraries above" >&2
	exit 1
fi

cat > "$dir/env.sh" <<EOF
#!/usr/bin/env bash
# Runs a command with the runner image's amd64v3 libgmsh and OCCT first
# (tools/ci/image-gmsh.sh).
export PYTHONPATH="$python\${PYTHONPATH:+:\$PYTHONPATH}"
export LD_LIBRARY_PATH="$lib\${LD_LIBRARY_PATH:+:\$LD_LIBRARY_PATH}"
exec "\$@"
EOF
chmod +x "$dir/env.sh"
"$dir/env.sh" python3 -c 'import gmsh; print("gmsh", gmsh.__version__, "from", [l.split()[-1] for l in open("/proc/self/maps") if "libgmsh" in l][0])'
