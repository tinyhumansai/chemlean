# 2. Embed the language in Python

- **Status:** Accepted
- **Date:** 2026-12-10

## Context

The project needs a simple, Lean-inspired language for stating and checking
chemistry. It could be a library in Lean 4, a new language with its own parser, or
a vocabulary inside Python.

## Decision

Programs are Python files named `*.chem.py`. Chemical notation is read from strings,
and theorems are functions checked by exact computation. There are no runtime
dependencies.

## Consequences

- Programs need no new syntax, and Python's editors, libraries, and tools just work.
- There is no proof kernel. Theorems cover the concrete cases they compute, not
  statements about all reactions, which Lean could prove.
- Checking a program executes it, and a program can alter the checker from within.
  A successful check is only as trustworthy as the program's author.
