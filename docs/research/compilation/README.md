# Compilation: staying fast while staying exact

What it costs to check a Chemlean program, what other languages did about the same problem,
and what to do here. The companion pages carry the detail:

- [`measurements.md`](measurements.md) — the measured baseline, the profile, the
  microbenchmarks, and a benchmark harness for CI.
- [`exact-arithmetic.md`](exact-arithmetic.md) — exact and bounded arithmetic: `Fraction`,
  denominator growth, GMP, Arb and ball arithmetic, and the three representations Chemlean
  could use.
- [`caching-plan.md`](caching-plan.md) — content-addressed caching, query memoisation,
  separate compilation, the staged plan, and what an ADR would have to say.

## Conclusions

**Chemlean is not slow because it is embedded in Python, and not slow because it is exact.
It is slow because it is exact using the wrong representation.** Checking all 58 programs
takes 4.75 s. `import chemlean` is 40 ms of that — under 1% — so none of the
Python-startup literature applies. Roughly 57% of profiled self time is inside
`fractions.Fraction` and `units._round`, and `math.gcd` alone is called 6.75 million times.
Half of all inexact values are already dyadic after rounding, so for those, every one of
those gcds is pure waste.

**The representation to move to is the one Arb chose.** Chemlean's
`Quantity(value, dimension, error)` is midpoint-radius interval arithmetic, independently
reinvented, and ADR 0004 got the design right. Arb's difference is that its midpoint is a
binary floating-point number rather than a rational, which is why Johansson can report ball
multiplication at about 1x the cost of unchecked MPFR floating point. An integer mantissa
plus a binary exponent is available in pure Python, needs no dependency, and measured 294 ns
against 12,725 ns per bounded multiply on a prototype — a bound on the win, not a promise.

**Two programs are 61% of the run.** `double_slit` (1.57 s) and `rutherford_scattering`
(1.37 s); the median program is 6 ms. That is why a 96-core parallel run only reached 2.4x.
Any plan that reports one number for "compile time" will mislead.

**There is about 19% of a cold run lying on the floor.** The CLI calls `check_file`
directly while `use` keeps its own memo, so 58 files cause 89 executions. One shared cache
fixes it, with no new concepts and no new trust assumptions.

**Caching a verdict is sound only to the extent programs are pure, and Chemlean cannot
enforce purity.** Unison's never-invalidated cache works because its type system forbids
I/O in a cached expression; ADR 0002 chose Python precisely so programs need no new syntax,
which is the same decision inverted. So: cache on a content hash of the source plus the
transitive hashes of dependencies plus the toolchain, keep it off in CI by default, label
cached results in the output, and say in the documentation that a cached "ok" is a claim
about a past run.

**Do the algorithm before the compiler.** Lean's 2026 import work and mypy's cache
rewrites each bought single-digit to 2x; one `DiscrTree` fix bought 10% of `import Mathlib`
by removing a non-linearity. Rewriting the tool in a fast language is what bought Ruff and
`tsc` their order of magnitude, and neither case transfers: Chemlean's hot loop is a `for`
statement in a user's `.chem.py` file, not in the checker.

**Finally, the ban on floats costs almost nothing and should stay.** Everything expensive
here is the *representation* of exactness, not exactness itself.

## The systems

| System | Year | What it describes / does | How it runs or compiles | License | Maintained? | Link |
| --- | --- | --- | --- | --- | --- | --- |
| Arb / FLINT | 2012; merged into FLINT 2023 | rigorous real and complex arithmetic, arbitrary precision | C library; midpoint-radius balls over binary floats | LGPL-3.0 | yes — FLINT v3.6.0 released 2026-06-29, repo pushed 2026-12-10 | [flintlib.org](https://flintlib.org/doc/guide/types/ball-arithmetic.html) |
| python-flint | 2013– | Python bindings for FLINT/Arb | CPython extension (Cython) | MIT | yes — 0.9.0 released 2026-07-03 | [github](https://github.com/flintlib/python-flint) |
| gmpy2 | 2009– | GMP/MPFR/MPC rationals, integers, floats in Python | CPython extension | LGPL-3.0 | yes — v2.3.2 released 2026-10-04 | [github](https://github.com/aleaxit/gmpy) |
| mpmath | 2007– | arbitrary-precision floats and special functions | pure Python; uses gmpy2 if present | BSD-3-Clause | yes — 1.4.1 released 2026-03-15 | [mpmath.org](https://mpmath.org) |
| `fractions.Fraction` | 2008 (Python 2.6) | exact rationals | pure Python, stdlib | PSF | yes — ships with CPython | [docs](https://docs.python.org/3/library/fractions.html) |
| Lean 4 | 2021– | dependently typed proof assistant and language | elaboration to a kernel; `.olean` modules, memory-mapped | Apache-2.0 | yes — v4.36.0 released 2026-11-16 | [lean-lang.org](https://lean-lang.org) |
| Unison | 2019– | general-purpose functional language, content-addressed | definitions keyed by SHA3-512 of their AST; codebase is a database | MIT (repo `LICENSE`) | yes — release/2.0.2 on 2026-11-22 | [unison-lang.org](https://www.unison-lang.org/docs/the-big-idea/) |
| rustc queries | 2017– | Rust's incremental compilation | demand-driven queries, red-green colouring, saved query DAG | MIT / Apache-2.0 | yes — ships with Rust | [dev guide](https://rustc-dev-guide.rust-lang.org/queries/incremental-compilation.html) |
| Salsa | 2018– | reusable incremental-computation framework | memoised tracked functions, revisions, backdating, durability | Apache-2.0 / MIT | yes — salsa-v0.28.7 on 2026-11-28 | [salsa book](https://salsa-rs.github.io/salsa/) |
| rust-analyzer | 2018– | Rust language server | Salsa; no I/O in the engine, all input pushed in | MIT / Apache-2.0 | yes — ships with Rust tooling | [guide](https://rust-analyzer.github.io/book/contributing/guide.html) |
| Ruff | 2022– | Python linter and formatter | Rust; single pass per file, parallel, file-level cache | MIT | yes — 0.17.6 released 2026-11-19 | [astral.sh/ruff](https://astral.sh/ruff) |
| ty | 2025– | Python type checker and language server | Rust + Salsa, incrementality-first | MIT | yes — 1.3.0 released 2026-12-07 | [astral.sh/blog/ty](https://astral.sh/blog/ty) |
| mypy / mypyc | 2012– | Python type checker, compiled with its own compiler | incremental cache (binary + SQLite); mypyc emits C extensions | MIT | yes — 2.4.1 on PyPI 2026-10-28 | [mypy](https://mypy.readthedocs.io/en/stable/changelog.html) |
| TypeScript (Go port) | 2025– | TypeScript compiler, ported to Go | native code plus shared-memory concurrency; 4 parallel type checkers | Apache-2.0 | yes — typescript/v7.0.2 tagged 2026-07-08 | [devblogs](https://devblogs.microsoft.com/typescript/typescript-native-port/) |
| Zig | 2016– | systems language | self-hosted backends; experimental incremental compilation + `--watch` | MIT | yes — 0.15.1 released 2025-08-29, repo pushed 2026-12-09 | [ziglang.org](https://ziglang.org/download/0.15.1/release-notes.html) |
| Bazel | 2015– | build system | content-addressed action keys; Action Cache + CAS, local and remote | Apache-2.0 | yes — actively developed; Bazel 9 referenced in 2025 writing | [bazel.build](https://bazel.build/remote/cache-remote) |
| pint | 2012– | units and dimensional analysis in Python | runtime `Quantity` wrapper over a unit registry | BSD-3-Clause | yes — 0.26.2 on PyPI 2026-10-19 | [pint](https://pint.readthedocs.io/en/develop/advanced/performance.html) |
| LMS (Scala) | 2010 | embedded-DSL staging driven by types | `Rep[T]` types mark the next stage; generates code | BSD (Scala ecosystem) | research artefact; the ideas live on in later work | [CACM](https://cacm.acm.org/research/lightweight-modular-staging/) |
| JAX | 2018– | numerical DSL embedded in Python | traces Python to a jaxpr, compiles via XLA | Apache-2.0 | yes — widely used | [paper](https://cs.stanford.edu/~rfrostig/pubs/jax-mlsys2018.pdf) |
| Roc | 2019– | functional language, fast-compilation goal | own backends; caching under active development | UPL-1.0 | yes — 0.1.0 released 2026-11-30 | [github](https://github.com/roc-lang/roc) |

Licenses marked "repo `LICENSE`" are from the repository's own file where the GitHub API
reports `NOASSERTION`. Maintenance evidence is the latest release tag and date from the
GitHub API, read on 2026-12-10.

## The systems that matter most

### Arb and FLINT — the representation Chemlean should have

Johansson's design statement ([DOI
10.1109/TC.2017.2690633](https://doi.org/10.1109/TC.2017.2690633)) describes Chemlean's
`Quantity` almost exactly: a real number as an enclosure `[m ± r]`, with only `m` tracked to
full precision because "a few digits suffice for `r`". The example in the paper:

```text
π ∈ [3.14159265358979323846264338328 ± 1.07·10⁻³⁰]
```

FLINT's radius is a 30-bit mantissa; Chemlean rounds its error to 32 bits. The agreement is
strong evidence ADR 0004 chose correctly.

**Right:** the inclusion principle as the documented contract of every operation — "every
operation returns a ball that contains all possible exact results for inputs in the input
balls". Error-bound reasoning lives in the library, not in each caller. Cost parity: the
paper's Table II has Arb's ball multiply at 0.99–1.23x an MPFR float multiply from 64 to
32,768 bits, and about half MPFI's endpoint intervals, because only the midpoint needs
precision.

**Where it stopped, for Chemlean's purposes:** the midpoint is a binary float, so `1/3` is
not exact. That is a real loss for a language whose molar masses are rationals. And the
paper's own warning is the honest counterweight to all of this: cross-testing Arb against
MPFR 3.1.3 "revealed cases where MPFR 3.1.3 gave incorrect results for square roots, Bessel
functions, and the Riemann zeta function". Automated error tracking does not make the
implementation of the error tracking correct.

### Unison — content addressing, and why it cannot be copied wholesale

Each definition is identified by a hash of its syntax tree with dependencies replaced by
their hashes ([The big idea](https://www.unison-lang.org/docs/the-big-idea/)):

```text
increment : Nat -> Nat
increment n = n + 1

-- what Unison hashes, with the name of (+) replaced by its hash
increment = (#arg1 -> #a8s6df921a8 #arg1 1)
```

**Right:** the key. Hash-of-content, transitively closed over dependencies, means the cache
is never invalidated rather than invalidated carefully. "Once anyone has parsed and
typechecked a definition and added it to the codebase, no one has to do that ever again."
And the test cache falls out for free: "There's no need to rerun a deterministic test if
none of its dependencies have changed."

**Where it stopped:** the guarantee rests on the type system. The docs are explicit —
"Unison's type system won't let you do I/O inside one of these watch expressions or anything
else that would make the result change from one evaluation to the next." Chemlean has no
such lever by construction. It can borrow the key and must not borrow the confidence.

### rustc, Salsa and rust-analyzer — invalidation done carefully

rustc saves query results and the query DAG and colours nodes red or green on the next run.
Two refinements are worth having at Chemlean's scale.

**Early cutoff.** "Even if some inputs to a query changes, it may be that it still produces
the same result as the previous compilation. … after executing a query, we always check
whether it produced the same result as the previous time. If it did, we can still mark the
query as green." Salsa calls it backdating. For Chemlean: edit a comment in a library
program and nothing that `use`s it needs rechecking — if the key is over the *exported
names*, not the source text.

**Durability.** Group inputs by how often they change. The rust-analyzer post reports that
before durabilities, "any change to `src/lib.rs` necessitates checking all queries related
to standard library (which adds up to about 300ms)". ty marks third-party and vendored files
HIGH durability for the same reason. Chemlean's split is free: `src/lib/` is durable, the
user's program is not.

**Where it stopped:** the warning in the same post is the one to carry forward — the real
work is "introducing effective early cutoff shields and preventing volatile details like
positions from accidentally sneaking in". Any Chemlean key that contains a line number
invalidates on every keystroke.

### Lean 4 — separate compilation for a checker

The closest relative: a checker whose cost is elaboration, with a persistent import format.
Its 2025–2026 work is all about not paying for imports.

- Stop exporting `def` bodies unless marked `@[expose]`
  ([PR 8221](https://github.com/leanprover/lean4/pull/8221), 15 May 2025) and restrict
  imported IR to signatures ([PR 8664](https://github.com/leanprover/lean4/pull/8664), 27
  June 2025): `.olean.server` size −99.5%, `import Lean` instructions −7.1%.
- Write per-module constant prefix trees into the `.olean` and merge them lazily
  ([PR 14362](https://github.com/leanprover/lean4/pull/14362), merged 23 October 2026):
  Mathlib build −3.0% wall, importing all of Mathlib −3.4% CPU and −128 MB, "time spent
  importing during the build drops by 36%", files +1.1%. The PR also lists its own
  regressions: core-library instructions +2.4%, lint +15% CPU.
- Snapshot post-import elaboration state across runs: `--incr-save` / `--incr-load`,
  experimental in 4.32.0 (13 July 2026); a loader fix took warm load of an `import Mathlib`
  snapshot "from ~30 s to ~0.8 s".
- And the lesson that outranks all of them: one `DiscrTree` insertion fix cut `import
  Mathlib` "by approximately 10% by eliminating a non-linearity in the insertion
  algorithm".

**Where it stopped:** the import-state snapshot is still behind experimental flags after
years of work, and the module system that makes the export restrictions possible is itself
labelled experimental. This is the hardest part of the problem for the best-resourced team
in the field. Chemlean should take the cheap half (hash-keyed verdicts, an export-shaped
cache) and not attempt the expensive half.

**Non-linearity, in Chemlean:** `use` calls `LIBRARY.rglob("*.chem.py")` and sorts the
result on every import, to resolve one name. 212 calls over 46 files today; it does not show
in the profile and it will.

### TypeScript's Go port — where 10x actually came from

Reported 10x across six codebases, VS Code 77.8 s to 7.5 s ([11 March
2025](https://devblogs.microsoft.com/typescript/typescript-native-port/)); project load in
the editor 9.6 s to 1.2 s; memory roughly halved. In the launch talk Hejlsberg splits it:
"about half of the performance gain comes from moving to native code, the other half comes
from our ability to use concurrency", and demonstrates it — old compiler 7 s, new one forced
single-threaded 2 s, concurrent under 1 s. Parsing and binding are "embarrassingly
parallelizable"; type checking is not, so four type checkers each take a quarter of the
files, "at the cost of maybe consuming 20 to 25% more memory".

**Right:** the thing that made the concurrency possible was a decade-old design decision —
immutable ASTs after parse and bind. Hejlsberg: "it was like a compiler that was actually
very well suited for concurrency but was sort of locked in a box". Chemlean's values are
frozen dataclasses; the equivalent decision is already made.

**Where it stopped, as evidence:** these are vendor measurements, consistently reported
with the method described, and I found no independent reproduction. And the port is a port:
the team chose Go explicitly for a "structurally similar codebase", not for the fastest
possible design. Rewriting Chemlean's checker in Rust would speed up the checker, which is
not where the time is.

### Ruff and ty — what fast Python tooling actually did

Ruff's first post measured "~150x faster than Flake8 on macOS (~25x faster if you hack
Flake8 to enable multiprocessing)" ([30 August
2022](https://notes.crmarsh.com/python-tooling-could-be-much-much-faster)); the current
claim is 10–100x. Notice how much of the headline is Flake8 being single-process, and that
two of the three stated reasons are not Rust: a per-file cache ("if you edit a single file
in CPython and re-run `ruff`, it's 60ms total") and a single pass that reads and parses each
file exactly once instead of once per wrapped tool. A later change — replacing the generated
parser with a hand-written recursive-descent one — gave ">2x faster" parsing and "a 20-40%
speedup for all linting and formatting invocations" ([Ruff
v0.4.0](https://astral.sh/blog/ruff-v0.4.0), 18 April 2024). Concurrency alone took a cold
check of `black` from 125.2 ms to 36.1 ms on 12 cores ([PR
13049](https://github.com/astral-sh/ruff/pull/13049)).

ty claims "between 10x and 60x faster than mypy and Pyright" without caching and, in an
editor after editing a load-bearing PyTorch file, "recomputes diagnostics in 4.7ms: 80x
faster than Pyright (386ms) and 500x faster than Pyrefly (2.38 seconds)"
([astral.sh/blog/ty](https://astral.sh/blog/ty)). Vendor claims; the architecture is Salsa.

**Where it stopped:** nothing here addresses the cost of running a user's program. These are
static analysers; Chemlean is an interpreter with a verdict.

### mypy and mypyc — the in-family comparison

mypy is the same shape as Chemlean: a Python tool whose cost is proportional to the code it
reads. Two of its answers are directly relevant. First, caching: a binary fixed-format cache
that "makes incremental builds up to twice as fast", and `--sqlite-cache` on by default
because "slow file system operations used to be a bottleneck". Second, compilation: mypyc
compiles mypy itself and "makes mypy 3-5x faster than when interpreted with pure Python",
with annotated code "often 1.5x to 5x faster when compiled"
([mypyc](https://mypyc.readthedocs.io/en/stable/introduction.html)).

**Right for Chemlean:** mypyc's precondition is annotated, strictly typed code, which
`src/chemlean/` already is. The 3–5x range is the realistic upper bound on compiling
`units.py` and `functions.py`.

**Where it stopped:** mypyc's own docs say it "is currently alpha software … only
recommended for production use cases with careful testing", and generated code "is to be
compiled for each major Python release". That is a wheel matrix and a build pipeline against
a project whose `pyproject.toml` says "Keep this empty: the checker is easier to trust when
it is all in this repository."

### Zig — check-only, incremental, watched

The most useful single data point in this whole review: with `-Dno-bin -fincremental
--watch`, a half-million-line codebase takes "14s to generate (no) compile errors" cold and
"only 63ms to perform reanalysis of only the changed code" ([0.14.0 release
notes](https://ziglang.org/download/0.14.0/release-notes.html)). Separately, the self-hosted
x86_64 backend gave "around a 5x decrease compared to LLVM in most cases" and let the core
team build the compiler "in just a few seconds rather than 1-2 minutes" ([0.15.1 release
notes](https://ziglang.org/download/0.15.1/release-notes.html)).

**Right:** the combination, not any one piece. Check-only mode removes the back end;
incrementality removes unchanged work; the watcher removes process startup. Chemlean is
already check-only by nature.

**Where it stopped, and it is a warning:** after years of work incremental compilation is
still experimental and "has known bugs and can lead to miscompilations or incorrect compile
errors". An incremental checker that reports a wrong verdict is worse than a slow one, which
is the whole argument for conservative cache keys and a documented `--no-cache`.

### Bazel — how to get a content-addressed cache wrong

The failure mode, from Merino's walkthrough ([5 September
2025](https://jmmv.dev/2025/09/bazel-remote-caching.html)): "if the cache keys fail to
capture some detail of the execution environment … we can end up with object files that are
incompatible across machines because the glibc version is not part of the cache key." And
the trust conclusion: write access to the Action Cache must be restricted to trusted CI,
because "the content of the AC is precious".

**What Chemlean must put in its key, by analogy:** the Chemlean version, the CPython minor
version, and `units.PRECISION`. Omit any one and the cache is correct until an upgrade.

### Embedded-DSL technique — staging, and what Python can and cannot check

Chemlean is an embedded DSL that works by operator overloading. The alternatives in the
literature are *staging*: build a representation first, then evaluate or compile it. Taha
and Sheard's MetaML ([DOI
10.1016/S0304-3975%2800%2900053-0](https://doi.org/10.1016/S0304-3975%2800%2900053-0)) defines
the discipline; Rompf and Odersky's LMS ([CACM
2012](https://cacm.acm.org/research/lightweight-modular-staging/)) shows it as a library,
"driven entirely by types, and no special syntax is required" — you change a variable's
type from `Double` to `Rep[Double]` and it becomes next-stage. JAX does the Python version
by tracing ([Frostig, Johnson and
Leary](https://cs.stanford.edu/~rfrostig/pubs/jax-mlsys2018.pdf)), and its own docs are
candid about the limit: a traced function "can't support data-dependent Python control
flow" ([Autodidax](https://docs.jax.dev/en/latest/autodidax.html)), and TensorFlow Eager's
paper notes tracing "fully unrolls Python `for` and `while` loops, potentially creating
large graphs" ([arXiv:1903.01855](https://arxiv.org/abs/1903.01855)).

That is decisive for Chemlean. `rutherford_scattering.chem.py` has a `fly` function with a
data-dependent loop. Tracing it would unroll or fail.

On types: Python cannot check units statically, and this is not a tooling gap that will
close. pint's maintainers worked through it in [issue
778](https://github.com/hgrecco/pint/issues/778) — "`Quantity[ureg.litre]` would need to be
a reference to `Quantity[Dimensionality[Length, Length, Length]]` … I don't see a way of
making it possible to do this generically". astropy's conclusion ([issue
14134](https://github.com/astropy/astropy/issues/14134)) is that it needs a mypy plugin plus
variadic typing, and "the scale of the problem … proven too large". F# has units of measure
in the type system, so they "disappear at runtime: computations are only performed with
native types and the unit checking does not create any overhead"
([impunity](https://journals.open.tudelft.nl/joas/article/download/7071/5626?inline=1)) —
and Chemlean cannot have that while it is Python.

The cost of runtime dimension checking is real and known. pint's own performance page shows
`q1 - q2` at 8.24 µs against `q1.magnitude - q2.magnitude` at 214 ns — a 38x overhead for
the wrapper alone ([Optimizing
Performance](https://pint.readthedocs.io/en/develop/advanced/performance.html)). Chemlean's
dimension is a 7-tuple of small ints compared with `!=`, which is far cheaper than pint's
registry lookup; the general warning still stands, and the measured profile confirms the
cost is in the *numbers*, not the dimensions.

On hash consing: do not reach for it as a speed measure. Filliâtre and Conchon's own
benchmark ([DOI 10.1145/1159876.1159880](https://doi.org/10.1145/1159876.1159880)) went
from 91.5 s to **195 s** with hash consing alone, and only reached 5.06 s once the recursive
functions were memoised on top of it. Interning pays when it turns deep equality into
pointer equality for a memo table, not otherwise.

### Diagnostics and agent ergonomics

Elm set the standard with ["Compiler Errors for
Humans"](https://elm-lang.org/news/compiler-errors-for-humans) (2015) and ["Compilers as
Assistants"](https://elm-lang.org/news/compilers-as-assistants) (2016): "A compiler should
not just detect bugs, it should then help you understand why there is a bug." Rust's RFC
1644 adopted the approach and named its source — "Draw inspiration from Elm as well as
Dybuk" — and settled on a structure Chemlean's `Problem(line, message)` cannot express: a
header with a code, a line-number column separated by a wall, primary labels for the *what*
and secondary labels for the *why* ([RFC
1644](https://rust-lang.github.io/rfcs/1644-default-and-expanded-rustc-errors.html)). The
rustc dev guide's style rules are directly usable as-is: lowercase, no trailing
punctuation, "the word 'illegal' is illegal", backticks around identifiers, and "reduce the
span to the smallest amount possible that still signifies the issue"
([diagnostics](https://rustc-dev-guide.rust-lang.org/diagnostics)).

For machines: LSP's `Diagnostic` carries range, severity, code, source, message, tags, and
`relatedInformation`
([LSP 3.19](https://microsoft.github.io/language-server-protocol/specifications/lsp/3.19/specification/));
SARIF 2.1.0 is the OASIS standard for tool output as JSON, with 2.2 in committee draft as of
9 October 2026 ([OASIS](https://docs.oasis-open.org/sarif/sarif/v2.2/sarif-v2.2.html)).
`llms.txt`, proposed by Jeremy Howard on 3 September 2024, is a Markdown convention for
pointing an agent at a site's own documentation ([llmstxt.org](https://llmstxt.org/)).

Chemlean already has an advantage worth protecting. Because it is embedded in Python, a
source position comes for free: `ast` nodes carry `lineno`, `col_offset`, `end_lineno` and
`end_col_offset`, and `checker._line_of` already walks a traceback to find the innermost
line in the program. The hard part of source positions in an embedded DSL — knowing where in
the user's text an overloaded operator was written — is solved by executing statement by
statement, which `check` already does.

## What Chemlean should take

Each item is tied to the evidence above. Syntax and code sketches are **proposals**, not
existing features.

1. **Share one result cache between the CLI and `use`.** Measured 19% of a cold run, zero
   new concepts. Do this first. ([measurements.md](measurements.md))
2. **Replace the `Fraction` midpoint of an inexact quantity with an integer mantissa and a
   binary exponent, keeping `Fraction` for exact values.** This is Arb's representation in
   pure Python. Measured 294 ns against 12,725 ns per bounded multiply on a prototype whose
   error update was simplified, so treat it as a ceiling. Largest win available; highest
   risk, concentrated in the code ADR 0004 protects. Conflicts with nothing in ADR 0004's
   decision, but makes `Quantity.value: Fraction` a derived property — a public API change
   needing a Consequences note. ([exact-arithmetic.md](exact-arithmetic.md))
3. **Round exact values too, when they exceed a size ceiling — or refuse.** One value during
   `double_slit.chem.py` reached 1,660,949 bits. Today nothing bounds an exact intermediate.
   The choice is between silently converting to an inexact value with a bound (changes
   semantics) and raising a `ChemError` that says the computation needs restating (keeps
   them). Prefer the error: "Reject, do not guess" is already the project's rule.
4. **Adopt the inclusion principle as a stated contract, not a docstring convention.**
   FLINT writes it once and holds every function to it. Chemlean should state it in
   `docs/specs/` and have `tests/test_error_bounds.py` named as its enforcement.
5. **Key a verdict cache on content, transitively, including the toolchain.** Hash the
   source, plus the keys of everything it `use`s, plus the Chemlean version, the CPython
   minor version, and `PRECISION`. Hashing all 58 programs costs 0.6 ms. Bazel's glibc
   lesson is why the toolchain belongs in the key; Unison's is why the dependency keys do.
   ([caching-plan.md](caching-plan.md))
6. **Cache the verdict, never the values.** Store `ok`, the problems with their lines, and
   the theorem and assertion counts. Do not pickle the `SimpleNamespace` that `use` returns:
   it holds arbitrary live Python objects, and reviving it is a code-execution surface.
7. **Keep the cache off in CI by default, and label cached results.** `gases.chem.py: ok
   (cached)`. A cached "ok" is a claim about a past run under a recorded toolchain, and the
   output should say so. `--no-cache` must exist and be documented beside the cache. This
   needs an ADR, because it qualifies ADR 0002's "Checking a program executes it".
8. **Add watch mode before a language server.** Zig's 14 s → 63 ms is the available prize,
   and the median Chemlean program is 6 ms. A long-lived process also keeps the library
   loaded, which is where Lean's snapshot work points.
9. **Widen `Problem` to a range, a code, and related locations.** Today it is
   `(line, message)`. LSP needs a range; Rust's RFC 1644 shows why a secondary label — the
   *why* — belongs beside the primary one. Chemlean's error about overlapping bounds is
   exactly a two-location message: here is the quantity, there is the other one.
   Proposal:

   ```python
   # PROPOSAL -- not a current feature
   @dataclass(frozen=True)
   class Problem:
       line: int
       message: str
       code: str                      # "overlapping-bounds", stable, searchable
       end_line: int | None = None
       column: tuple[int, int] | None = None
       related: tuple[tuple[int, str], ...] = ()   # the *why*, at its own position
   ```

10. **Add `--output json` emitting one object per problem.** Agents are a named audience for
    this language. Data to stdout, human text to stderr, exit code 1 on any problem.
    SARIF is the standard if Chemlean ever wants GitHub code scanning; plain JSON keyed the
    same way as `Problem` is enough first, and LSP's field names are a good schema to borrow
    so the language server has nothing to translate.
11. **Build the benchmark harness before the optimisations, not after.** Gate on operation
    counts (deterministic), report wall time (not). Full proposal in
    [`measurements.md`](measurements.md).
12. **Parallelise the CLI across processes, but do not expect much.** Measured 2.4x on 96
    threads, because two programs are 61% of the run. Buffer each program's stdout so output
    stays deterministic. Revisit after item 2 changes the shape.

### What not to copy

- **Do not rewrite the checker in Rust or Go.** `tsc`'s 10x is half native code and half
  concurrency over an immutable AST; Ruff's is a Rust single-pass linter. Neither touches
  the cost of running a user's `for` loop, which is where Chemlean's time is.
- **Do not reach for mypyc or PyO3 yet.** The honest ceiling is mypy's own 3–5x on the
  ~57% of time inside `units`/`fractions`, bought with a per-Python-version wheel matrix and
  the end of "all in this repository". Items 1–3 offer more for less.
- **Do not adopt `python-flint`'s `arb` as the numeric tower.** It would delete
  `functions.py`, and it would also make `Fraction(1, 3)` inexact. A language should not
  have two meanings of "exact".
- **Do not hash-cons `Quantity` for speed.** 91.5 s → 195 s in the original paper's own
  benchmark, before memoisation. Interning the handful of dimension tuples is safe and
  separate.
- **Do not trace or stage programs.** JAX and TensorFlow both document the limit: tracing
  cannot express data-dependent control flow, and Chemlean's experiments use it.
- **Do not chase CPython versions.** 3.14 was 4.98 s against 3.12's 4.75 s here. The
  tail-call interpreter's "3-5% on pyperformance" does not reach big-integer arithmetic.
- **Do not try to check units with mypy.** pint and astropy both concluded it needs a plugin
  and variadic generics; astropy's maintainers called the scale "too large". Runtime
  dimension checks are the right answer in Python, and the profile says they are not the
  cost.
- **Do not relax the float ban.** Arb's cost parity is the argument: rigorous bounds cost
  about 1x over unchecked floats once the representation is right.

## Open questions

- **What does "fast enough" mean here?** Nothing in the literature gives a target for a
  checker whose programs are simulations. Ruff's "~300-500ms is real-time feedback" is about
  linting. 4.75 s for 58 programs may already be fine; 4.75 s for 580 will not be. The
  benchmark harness answers this empirically; no source does.
- **Can early cutoff work at all here?** rustc and Salsa get their biggest wins by keying on
  a derived value rather than the source. Chemlean's derived value is a namespace of live
  Python objects, which has no stable hash. Is there a hashable summary of a library
  program's exports — names, types, and the `Fraction`s among them — that is cheap to compute
  and genuinely captures what a dependant can observe? Unresolved.
- **How much of the slow programs is irreducible?** `double_slit` sums amplitudes over paths
  and `rutherford_scattering` integrates a trajectory. Both are O(steps) by construction.
  ADR 0004 already says experiments "prefer direct sums and closed forms to long
  step-by-step simulations"; nobody has measured how much of the 1.57 s and 1.37 s survives
  a careful rewrite, so the attribution between "slow arithmetic" and "many operations" is
  unknown.
- **Where should the error bound live when the midpoint is dyadic?** Arb keeps the radius at
  30 bits and the midpoint at full precision. Chemlean rounds the error to 32 bits. Nobody
  has shown whether the *existing* bound proofs in `functions.py` survive the change of
  midpoint representation unchanged, or need new guard-bit arguments.
- **Can a verdict cache be made sound without changing the language?** Items 5–7 make it
  honest, not sound. Unison needed a type system; F# needed units in types. Whether a
  Python-embedded DSL can get a *guarantee* of purity by any means short of sandboxing the
  interpreter is not settled by anything read here.
- **Is there precedent for a checker that caches results of running arbitrary code?** Build
  systems cache process outputs (Bazel) and languages cache pure evaluation (Unison). A tool
  that caches "I ran your arbitrary program and it was fine" appears to be unexplored
  territory, which is a reason for caution rather than for invention.

## Sources

Arithmetic and exactness

- Fredrik Johansson, "Arb: Efficient Arbitrary-Precision Midpoint-Radius Interval
  Arithmetic", *IEEE Transactions on Computers* 66(8), 2017, 1281–1292. DOI
  [10.1109/TC.2017.2690633](https://doi.org/10.1109/TC.2017.2690633). Preprint:
  [arXiv:1611.02831](https://arxiv.org/abs/1611.02831).
- FLINT, ["Ball arithmetic"](https://flintlib.org/doc/guide/types/ball-arithmetic.html).
- [Arb repository](https://github.com/flintlib/arb) (archived 2023, merged into FLINT) and
  its speed comparison against mpmath and Mathematica.
- Joachim von zur Gathen and Jürgen Gerhard, *Modern Computer Algebra*, 3rd ed., Cambridge,
  2013; chapter 5 "Modular algorithms and interpolation", DOI
  [10.1017/CBO9781139856065.007](https://doi.org/10.1017/cbo9781139856065.007).
- Elizabeth Arnold, "Modular algorithms for computing Gröbner bases", *Journal of Symbolic
  Computation*, 2003. DOI
  [10.1016/S0747-7171%2802%2900140-2](https://doi.org/10.1016/S0747-7171%2802%2900140-2).
- Daniel E. Steffy, "Exact solutions to linear systems of equations using output sensitive
  lifting", 2011. DOI [10.1145/1940475.1940513](https://doi.org/10.1145/1940475.1940513).
- Oleg Lobachev, *Implementation and Evaluation of Algorithmic Skeletons*, 2011. DOI
  [10.17192/z2011.0650](https://doi.org/10.17192/z2011.0650).
- [python-flint](https://github.com/flintlib/python-flint),
  [gmpy2](https://github.com/aleaxit/gmpy), [mpmath](https://mpmath.org).

Compilation, caching and incrementality

- Rust Compiler Development Guide, ["Incremental
  compilation"](https://rustc-dev-guide.rust-lang.org/queries/incremental-compilation.html)
  and ["Queries: demand-driven
  compilation"](https://rustc-dev-guide.rust-lang.org/query.html).
- Salsa book, ["Algorithm"](https://salsa-rs.github.io/salsa/reference/algorithm.html) and
  ["Fetch"](https://salsa-rs.github.io/salsa/plumbing/fetch.html).
- rust-analyzer, ["Durable
  Incrementality"](https://rust-analyzer.github.io/blog/2023/07/24/durable-incrementality.html),
  24 July 2023, and the [contributor
  guide](https://rust-analyzer.github.io/book/contributing/guide.html).
- Unison, ["The big idea"](https://www.unison-lang.org/docs/the-big-idea/) and the
  [repository](https://github.com/unisonweb/unison/).
- Lean 4: [PR 8221](https://github.com/leanprover/lean4/pull/8221), [PR
  8664](https://github.com/leanprover/lean4/pull/8664), [PR
  14362](https://github.com/leanprover/lean4/pull/14362), [commit
  693e86e](https://github.com/leanprover/lean4/commit/693e86edcd), [4.32.0 release
  notes](https://lean-lang.org/doc/reference/latest/releases/v4.32.0/), and
  [`Lean.Environment`](https://lean-lang.org/doc/api/Lean/Environment.html).
- Julio Merino, ["Understanding Bazel remote
  caching"](https://jmmv.dev/2025/09/bazel-remote-caching.html), 5 September 2025; Bazel,
  ["Debugging Remote Cache Hits"](https://bazel.build/remote/cache-remote).
- Zig [0.14.0](https://ziglang.org/download/0.14.0/release-notes.html) and
  [0.15.1](https://ziglang.org/download/0.15.1/release-notes.html) release notes; [issue
  21165](https://github.com/ziglang/zig/issues/21165).
- Anders Hejlsberg, ["A 10x Faster
  TypeScript"](https://devblogs.microsoft.com/typescript/typescript-native-port/), 11 March
  2025; ["Announcing TypeScript Native
  Previews"](https://devblogs.microsoft.com/typescript/announcing-typescript-native-previews/),
  22 May 2025; ["Announcing TypeScript 7.0
  Beta"](https://devblogs.microsoft.com/typescript/announcing-typescript-7-0-beta/), 21 April
  2026; ["Why Go?"](https://github.com/microsoft/typescript-go/discussions/411).
- Charlie Marsh, ["Python tooling could be much, much
  faster"](https://notes.crmarsh.com/python-tooling-could-be-much-much-faster), 30 August
  2022; [Ruff v0.4.0](https://astral.sh/blog/ruff-v0.4.0); [ty](https://astral.sh/blog/ty);
  Ruff [PR 13049](https://github.com/astral-sh/ruff/pull/13049) and [PR
  12566](https://github.com/astral-sh/ruff/pull/12566); [LWN on
  Ruff](https://lwn.net/Articles/930487/).
- [mypy changelog](https://mypy.readthedocs.io/en/stable/changelog.html);
  [mypyc introduction](https://mypyc.readthedocs.io/en/stable/introduction.html).

Python levers

- [What's New in Python 3.14](https://docs.python.org/3/whatsnew/3.14.html); [PEP
  779](https://peps.python.org/pep-0779/) (free-threaded Python supported, resolved 16 June
  2025); [PEP 734](https://peps.python.org/pep-0734/) and
  [`concurrent.interpreters`](https://docs.python.org/3/library/concurrent.interpreters.html);
  [free-threading HOWTO](https://docs.python.org/3/howto/free-threading-python.html).
- [PyO3 features reference](https://pyo3.rs/main/features).

Embedded-DSL technique

- Walid Taha and Tim Sheard, "MetaML and multi-stage programming with explicit annotations",
  *Theoretical Computer Science*, 2000. DOI
  [10.1016/S0304-3975%2800%2900053-0](https://doi.org/10.1016/S0304-3975%2800%2900053-0).
- Tiark Rompf and Martin Odersky, ["Lightweight Modular
  Staging"](https://cacm.acm.org/research/lightweight-modular-staging/), *CACM*, 2012. DOI
  [10.1145/1942788.1868314](https://doi.org/10.1145/1942788.1868314).
- Roy Frostig, Matthew Johnson and Chris Leary, ["Compiling machine learning programs via
  high-level tracing"](https://cs.stanford.edu/~rfrostig/pubs/jax-mlsys2018.pdf), 2018;
  [Autodidax](https://docs.jax.dev/en/latest/autodidax.html).
- Akshay Agrawal et al., "TensorFlow Eager: A Multi-Stage, Python-Embedded DSL for Machine
  Learning", [arXiv:1903.01855](https://arxiv.org/abs/1903.01855).
- Jean-Christophe Filliâtre and Sylvain Conchon, "Type-safe modular hash-consing", 2006. DOI
  [10.1145/1159876.1159880](https://doi.org/10.1145/1159876.1159880).
- Michael Steindorfer and Jurgen Vinju, ["Performance Modeling of Maximal
  Sharing"](https://dl.acm.org/doi/10.1145/2851553.2851566), ICPE 2016.
- Mark van den Brand et al., ["Compiling Language Definitions: The ASF+SDF
  Compiler"](https://homepages.cwi.nl/~paulk/publications/TOPLAS02.pdf), *ACM TOPLAS*, 2002.
- pint, ["Optimizing
  Performance"](https://pint.readthedocs.io/en/develop/advanced/performance.html) and [issue
  778](https://github.com/hgrecco/pint/issues/778); astropy [issue
  14134](https://github.com/astropy/astropy/issues/14134); ["impunity: Enforcing Physical
  Unit Consistency at Definition Time in
  Python"](https://journals.open.tudelft.nl/joas/article/download/7071/5626?inline=1).

Diagnostics and machine-readable output

- Evan Czaplicki, ["Compiler Errors for
  Humans"](https://elm-lang.org/news/compiler-errors-for-humans), 2015, and ["Compilers as
  Assistants"](https://elm-lang.org/news/compilers-as-assistants), 2016.
- Rust [RFC
  1644](https://rust-lang.github.io/rfcs/1644-default-and-expanded-rustc-errors.html); Rust
  Blog, ["Shape of errors to
  come"](https://blog.rust-lang.org/2016/08/10/Shape-of-errors-to-come/), 10 August 2016;
  rustc dev guide, ["Errors and
  lints"](https://rustc-dev-guide.rust-lang.org/diagnostics).
- [LSP
  3.19 specification](https://microsoft.github.io/language-server-protocol/specifications/lsp/3.19/specification/).
- OASIS, [SARIF 2.2 committee
  draft](https://docs.oasis-open.org/sarif/sarif/v2.2/sarif-v2.2.html), 9 October 2026, and
  [SARIF 2.1.0](https://www.oasis-open.org/standard/sarifv2-1-os/).
- Jeremy Howard, [llms.txt](https://llmstxt.org/), 3 September 2024.

Measurements in [`measurements.md`](measurements.md) and the microbenchmark figures quoted
here are my own, taken in this worktree on 2026-12-10; the method is stated there so they
can be rerun.
