# SEAS-MFEM theory manual

One paper-style LaTeX document that merges the theory of the SEAS models:
dynamic-phase Nitsche, quasi-dynamic-phase Nitsche, the fully dynamic cycle,
and its 2.5D in-plane and 3D settings.

## Layout

```text
main.tex                 document; chapter order
preamble/macros.tex      every symbol of Chapter 2 as a macro (single source of notation)
preamble/provenance.tex  the branch and commit each chapter describes
chapters/ch01..ch09      one file per chapter
appendices/              long derivations moved out of the chapters
```

## Rules

- Every symbol used in more than one chapter is defined in Chapter 2 (notation) and has a macro in `preamble/macros.tex`; chapters write it through the macro. A symbol needed by one derivation only is defined in a short table at the start of that chapter and may not reuse a Chapter 2 symbol.
- Each chapter describes the code of one commit, named in `preamble/provenance.tex`; updating a chapter to newer code changes that line and the text in the same commit.
- Theory only: no code links. A function or deck key may be named once in `\code{}`.
- Sketches are TikZ in the chapter source. Data plots, if any, come from a script kept beside the chapter.
- Each derivation step is written out; estimates say so and give their basis.

## Build

```bash
cd miniapps/seas/docs/theory-manual
latexmk -pdf main.tex
```

Needs a TeX Live with `latexmk`, TikZ, `cleveref`, `enumitem`, `mathtools`. The PDF is a build product and is not committed.
