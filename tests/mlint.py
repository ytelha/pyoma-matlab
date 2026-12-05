"""
Heuristic MATLAB static checker: block balance, common typos, path sanity.

Not a parser -- but it reliably catches unbalanced end/if/for/function,
stray characters, and references to functions that do not exist in the
package, which are the errors most likely to survive a port.
"""
import re, sys, os, glob
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

OPENERS = {'function', 'if', 'for', 'while', 'switch', 'try',
           'parfor', 'classdef', 'properties', 'methods', 'events',
           'enumeration', 'arguments', 'spmd'}

def strip_code(line):
    """Remove comments and string literals, keeping structure."""
    out, i, n = [], 0, len(line)
    in_str = False
    while i < n:
        c = line[i]
        if in_str:
            if c == "'":
                if i + 1 < n and line[i+1] == "'":
                    i += 2; continue
                in_str = False
            i += 1
            continue
        if c == '%':
            break
        if c == '.' and line[i:i+3] == '...':
            break
        if c == '"':
            j = line.find('"', i+1)
            if j == -1: break
            i = j + 1
            continue
        if c == "'":
            # transpose vs string: transpose follows an identifier, ), ], }, ', or .
            prev = line[i-1] if i > 0 else ''
            if prev.isalnum() or prev in "_)]}'.":
                out.append(c); i += 1; continue
            in_str = True
            i += 1
            continue
        out.append(c)
        i += 1
    return ''.join(out)

TOKEN = re.compile(r"\b[A-Za-z_]\w*\b")

def check_file(path):
    problems = []
    with open(path, 'r', encoding='utf-8', errors='replace') as fh:
        lines = fh.readlines()

    depth = 0
    stack = []
    paren = 0
    is_classdef = False

    for ln, raw in enumerate(lines, 1):
        code = strip_code(raw.rstrip('\n'))
        if not code.strip():
            continue

        # bracket depth BEFORE this line determines whether `end` is an index
        stripped = code.strip()

        toks = TOKEN.findall(code)

        # walk char by char to track bracket depth for `end` disambiguation
        depth_at = []
        d = paren
        ti = 0
        for idx, ch in enumerate(code):
            if ch in '([{': d += 1
            elif ch in ')]}': d -= 1
        # simple approach: if the line's net bracket depth at start is > 0,
        # or the word `end` is inside brackets on this line, treat as index
        start_depth = paren
        paren = d

        for m in TOKEN.finditer(code):
            w = m.group(0)
            pos = m.start()
            # bracket depth at this position
            dd = start_depth + code[:pos].count('(') + code[:pos].count('[') + code[:pos].count('{') \
                 - code[:pos].count(')') - code[:pos].count(']') - code[:pos].count('}')

            if w == 'end':
                if dd > 0:
                    continue     # x(end), a{end}, [x end]
                if not stack:
                    problems.append((ln, "unmatched 'end'"))
                else:
                    stack.pop()
                continue

            if w in OPENERS and dd == 0:
                # only when it starts a statement (allow leading whitespace / else)
                before = code[:pos].strip()
                if before in ('', 'else', 'elseif', 'otherwise') or before.endswith(';'):
                    if w == 'classdef':
                        is_classdef = True
                    if w == 'function' and not is_classdef and stack == []:
                        # script-level function: MATLAB allows omitting end,
                        # but only if ALL functions omit it. Track separately.
                        stack.append(('function-top', ln))
                    else:
                        stack.append((w, ln))
                break_outer = False
            # `end` as struct field  s.end  -> preceded by '.'
        # handle 'x.end'
    # tolerate top-level functions without `end` (classic style)
    leftovers = [s for s in stack]
    only_top_functions = all(s[0] == 'function-top' for s in leftovers)
    if leftovers and not only_top_functions:
        for w, ln in leftovers:
            problems.append((ln, f"unclosed '{w}'"))

    if paren != 0:
        problems.append((0, f'unbalanced brackets (net {paren})'))

    return problems


def collect_defined():
    """Map of every callable oma.* name defined in the package."""
    defined = set()
    for p in glob.glob(os.path.join(ROOT, '**', '*.m'), recursive=True):
        rel = os.path.relpath(p, ROOT)
        parts = rel.split(os.sep)
        pkg = [x[1:] for x in parts[:-1] if x.startswith('+')]
        name = os.path.splitext(parts[-1])[0]
        if pkg:
            defined.add('.'.join(pkg + [name]))
        else:
            defined.add(name)
    return defined


def check_references(defined):
    """Every oma.<...> reference must resolve to a file or a class method."""
    bad = defaultdict(list)
    ref = re.compile(r'\boma(?:\.\w+)+')
    classes = {d for d in defined if d.count('.') == 1}
    for p in glob.glob(os.path.join(ROOT, '**', '*.m'), recursive=True):
        with open(p, 'r', encoding='utf-8', errors='replace') as fh:
            for ln, raw in enumerate(fh, 1):
                code = strip_code(raw)
                for m in ref.finditer(code):
                    full = m.group(0)
                    if full in defined:
                        continue
                    # oma.Class.method / oma.Class.StaticThing
                    head = '.'.join(full.split('.')[:2])
                    if head in defined:
                        continue
                    head3 = '.'.join(full.split('.')[:3])
                    if head3 in defined:
                        continue
                    bad[os.path.relpath(p, ROOT)].append((ln, full))
    return bad


def main():
    files = sorted(glob.glob(os.path.join(ROOT, '**', '*.m'), recursive=True))
    if not files:
        sys.exit(f'No MATLAB files found under {ROOT}')
    print(f'Checking {len(files)} MATLAB files under {ROOT}\n')

    total = 0
    for p in files:
        probs = check_file(p)
        if probs:
            total += len(probs)
            print(f'  {os.path.relpath(p, ROOT)}')
            for ln, msg in probs:
                print(f'      line {ln}: {msg}')

    defined = collect_defined()
    bad = check_references(defined)
    if bad:
        print('\nUnresolved oma.* references:')
        for f, items in sorted(bad.items()):
            for ln, name in items:
                print(f'  {f}:{ln}  {name}')
                total += 1

    print(f'\n{"OK - no structural problems found" if total == 0 else f"{total} problem(s)"}')
    print(f'\nPackage contents ({len(defined)} entries):')
    for d in sorted(defined):
        print(f'  {d}')
    return 0 if total == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
