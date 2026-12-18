#!/bin/sh
# Declares the file type of .par parameter files as plain text / source code,
# so that the Finder preview (Quick Look, also extensions such as Syntax
# Highlight) and Spotlight treat them like text files.
#
#   sh tools/par-quicklook/install.sh            install into ~/Applications
#   sh tools/par-quicklook/install.sh uninstall  remove again
#
# The app does nothing when started; it only carries the type declaration
# (UTImportedTypeDeclarations), which LaunchServices reads on registration.
set -e
here=$(cd "$(dirname "$0")" && pwd)
app="$HOME/Applications/EvolveParTypes.app"
lsreg=/System/Library/Frameworks/CoreServices.framework/Frameworks/LaunchServices.framework/Support/lsregister

if [ "$1" = uninstall ]; then
	[ -d "$app" ] && "$lsreg" -u "$app" || true
	rm -rf "$app"
	qlmanage -r >/dev/null 2>&1 || true
	echo "removed $app"
	exit 0
fi

mkdir -p "$app/Contents/MacOS"
cp "$here/Info.plist" "$app/Contents/Info.plist"
printf '#!/bin/sh\nexit 0\n' > "$app/Contents/MacOS/EvolveParTypes"
chmod +x "$app/Contents/MacOS/EvolveParTypes"
codesign --force --sign - "$app" >/dev/null 2>&1 || true
"$lsreg" -f "$app"
qlmanage -r >/dev/null 2>&1 || true
qlmanage -r cache >/dev/null 2>&1 || true
echo "installed $app"
echo "new .par files get the type io.github.evolve.par; existing ones after"
echo "re-indexing (Finder restart or: mdimport <dir>)"
