"""Patch a COPY of the wQFM-GDL Java sources for validation of the C++ port.

usage: python3 -I instrument_gdl.py <copy dir containing src/> [--fix-key]

Always: adds the GdlDump hooks (no effect unless -Dgdl.dump / -Dgdl.trace are set):
  QFMDC.recurse        -> GdlDump.enter(book, level) after the level counter is raised
  QFMDC.oneInteration  -> GdlDump.passStart() at the start, GdlDump.move(...) after every chosen swap
--fix-key: InternalNode.convertToString keys a speciation tripartition by its two child components (unordered) and
  its parent-side component (separately). The released key sorts all three together, so tripartitions that differ
  only in which component is on the parent side are merged although they score differently.
"""
import sys


def patch(path, old, new, count=1):
    s = open(path).read()
    if s.count(old) != count:
        sys.exit(f"{path}: expected {count} occurrence(s) of {old!r}, found {s.count(old)}")
    open(path, "w").write(s.replace(old, new))


def main():
    d, fix = sys.argv[1], "--fix-key" in sys.argv[2:]
    q = f"{d}/src/QFMDC.java"
    patch(q, "        this.level++;\n", "        this.level++;\n        GdlDump.enter(book, this.level);\n")
    patch(q, "        double cg = 0;\n", "        GdlDump.passStart();\n        double cg = 0;\n")
    patch(q, "                swaps.add(x);\n", "                swaps.add(x);\n                GdlDump.move(x.isDummy, x.index, x.gain);\n")
    if fix:
        patch(f"{d}/src/PreProcessing/InternalNode.java",
              "        componentStrings.add(parent.toString());\n        Collections.sort(componentStrings);\n"
              "        return String.join(\"|\", componentStrings);\n",
              "        Collections.sort(componentStrings);\n"
              "        return String.join(\"|\", componentStrings) + \"#\" + parent.toString();\n")
    print(f"patched {d}" + (" (with key fix)" if fix else ""))


if __name__ == "__main__":
    main()
