# Sextant open-source release for echolifesciences.com — deploy notes

This package switches the Sextant pages on the Echo site to open source (GNU AGPL-3.0 + commercial licence)
and removes the login.

## Contents
- `sextant/index.html` — Sextant page: open-source licence card, GitHub links, new "Open source" section,
  versions updated to the paper (MR 0.1.11.1, Refine 0.2.35.0), no sign-in links.
- `sextant/licence/index.html` — new licence page (replaces the old academic licence page), with the
  third-party notices.
- `sextant/LICENSE.txt` — full text of the GNU AGPL-3.0.
- `sextant/THIRD_PARTY_NOTICES.txt` — third-party code and data (GeoStd, cctbx, SheetJS, fonts, reference data).
- `apps/*` — all programs (Pipeline, Process, MR, Build, Refine, Events, Batch, Phasing, Beamline Summary)
  with the open-source notice in the header, banner, footer, licence text and every output file
  (PDB/mmCIF/MTZ headers, reports, zip LICENCE.txt). Same program versions as before.
  Also fixed: one unescaped field in the Batch lessons list (security check of 17 Nov 2026).
- `_redirects.add` — one line to append to the site's `_redirects` file.

## Steps
1. Replace `/sextant/` and `/apps/` on the site with the folders in this package.
   Delete the old `.bak` files if any are still on the site.
2. Delete the login gate: remove `netlify/edge-functions/gate.ts` from the site repository
   (and any `[[edge_functions]]` entry for `/apps/*` in `netlify.toml`, if there is one).
3. Delete the `/account/` folder and append the line in `_redirects.add` to `_redirects`,
   so old links to the account pages land on `/sextant/`.
4. Remove any "Sign in" link left in other pages of the site (home page, lab tools).
5. Deploy and check, in a private window:
   - `/apps/refine/` opens without asking for a login and shows "Open source · AGPL-3.0";
   - `/sextant/licence/`, `/sextant/LICENSE.txt` and `/sextant/THIRD_PARTY_NOTICES.txt` open;
   - `/account/` redirects to `/sextant/`.
6. Supabase: the project is no longer needed. Export what you want to keep, tell the registered users
   that Sextant is now open source and that their accounts will be deleted, then delete the user data
   and the project (no personal data should be kept without a purpose).
7. Remove the `SUPABASE_ANON_KEY` environment variable from Netlify.

## Before going live
- The GitHub links point to https://github.com/asgodoy/sextant (repository, /releases, /issues and
  /blob/main/CONTRIBUTING.md). Make the repository public, with LICENSE, THIRD_PARTY_NOTICES and
  CONTRIBUTING.md, and put sextant-for-claude-0.1.6.zip in a release — or change the URL in the files.
- The repository must contain the source of exactly the versions served on the site (AGPL section 13).
