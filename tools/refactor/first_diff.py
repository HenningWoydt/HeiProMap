#!/usr/bin/env python3
"""first_diff.py <a.trace> <b.trace>: the first differing line of two trace files."""
import sys

a = open(sys.argv[1]).read().splitlines()
b = open(sys.argv[2]).read().splitlines()
print(f"{len(a)} / {len(b)} lines")
for i, (x, y) in enumerate(zip(a, b)):
    if x != y:
        if i > 0:
            print("  last same:", a[i - 1][:140])
        print(f"FIRST DIFF at line {i + 1}")
        print("  ", x[:220])
        print("  ", y[:220])
        break
else:
    print("no differing line in the common part" + ("" if len(a) == len(b) else " (lengths differ)"))
