# Biodatum SangerWeb 0.7

## Use it online
https://sanger.biodatum.io — everything runs in your browser; no code in the app uploads your files.

## No installation
Run `node build-html.js`, then open `SangerWeb.html` in Chrome, Edge, Firefox or Safari. Click **Demo** to try it.

## Desktop app (needs Node.js, LTS version)
    npm install
    npm start        # run
    npm run dist     # build an app for the system you are on, result in dist/

Build the Windows version on Windows, the Mac version on a Mac, the Linux version on Linux.
The builds are not code-signed, so Windows and macOS will warn on first start.

## Use
- Open all reads of one amplicon together. Reverse reads are flipped automatically.
- Phred: open the `.phd.1` file together with its `.ab1` (same file name stem).
- Drag across bases or a trace to trim: pick start or end in the small menu, or press Del (nearer end).
  Drag over grey bases and press Restore to bring them back. Changing Auto-trim resets manual trims.
- Click a base, then type to change it. Del = gap, + = insert column, Ctrl/Cmd+Z = undo.
- Tab jumps to the next problem column (red underline).
- Orange dot above a base: second peak above 35 % (possible heterozygote, or just noise).
- Line under a base: blue = quality 20+, red = below 20. Yellow background = edited. Grey = trimmed.

## Limits
- Restored bases are placed without gaps; use Re-assemble to align them properly.
- Save your work with File > Save project (.swproj). The undo history is not saved.
- Meant for a handful of reads, not shotgun assemblies. Reference up to 5000 bases.
- No heterozygous-indel deconvolution.

## Licence
Copyright (C) 2026 Sergio Vargas, Biodatum (biodatum.io)
SPDX-License-Identifier: GPL-3.0-or-later
This program is free software: you can redistribute it and/or modify it under the terms of the GNU General
Public License as published by the Free Software Foundation, either version 3 of the License, or (at your
option) any later version. It is distributed WITHOUT ANY WARRANTY. See the file LICENSE.

For research and teaching. Not for diagnostic use.

The bundled fonts Inter and Plus Jakarta Sans are under the SIL Open Font License (see `fonts/`).

## Development
`node test.js` runs the assembly test. Every push to `main` is tested and then published to GitHub Pages (`.github/workflows/ci.yml`).
