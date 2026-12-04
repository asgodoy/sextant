# Contributing to Sextant

Improvements, new detector formats and specialised instruments are welcome.

## What is most useful

**Results that disagree with the validation record.** Sextant is validated against
experimental data, and a case where it does worse than the record claims is the most
valuable report there is. Open an issue with the data set (or a pointer to it), the
instrument and version, and what you expected.

**New detector and file formats.** `Process` reads a limited set of image formats; adding
one is self-contained work.

**Benchmarks on your own difficult cases.** Hard space groups, twinning, pseudotranslation,
low resolution, weak anomalous signal.

## How the code is laid out

Each instrument under `web/` is a single self-contained HTML file: markup, styles and script
inline, no build step. That is deliberate — an instrument is one file you can read end to
end, serve from anywhere and archive with a paper. Please keep it that way: no bundler, no
framework, no external runtime dependency added to a page.

The command-line tools under `cli/` and `events-cli/` are Node.js and reuse the same pages
through a small bridge, so a change to an algorithm usually belongs in the page, not in the
CLI.

## Pull requests

- One subject per pull request.
- Say which data sets you tested on and what the numbers were before and after. For anything
  touching refinement, scaling or map calculation, R/R-free on at least one real case.
- Keep the existing style of the file you are editing.

## Contributor licence agreement

Sextant is released under the GNU AGPL-3.0 **and** offered under a separate commercial
licence by Echo Life Sciences. For that dual arrangement to hold, the project needs the right
to distribute your contribution under both.

So before a pull request is merged you will be asked to confirm, in the pull request itself:

> I am the author of this contribution, I have the right to submit it, and I grant Echo Life
> Sciences a perpetual, worldwide, irrevocable, royalty-free licence to use, modify and
> distribute it, including under licences other than the AGPL-3.0. I retain copyright in my
> contribution.

If your employer owns your work, get their agreement first. If you would rather not sign,
say so in the issue — a description of the problem and a failing case is still very welcome,
and someone else can write the patch.

## Reporting a security problem

Do not open a public issue. Email **licences@echolifesciences.com** with the details.

## Citing

If you use Sextant in published work, please cite:

> Godoy AS. *Sextant: open-source crystallographic software developed by an AI agent and
> validated against experimental data.* bioRxiv 2026.11.24.768798 (2026).
> doi:[10.64898/2026.11.24.768798](https://doi.org/10.64898/2026.11.24.768798)
