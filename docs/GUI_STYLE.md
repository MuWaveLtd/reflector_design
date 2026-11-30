# GUI style

The web GUI (`beamdesign/gui/static/`) should look like an engineering instrument, not a generic web dashboard.
This file records the choices so later changes keep them. The research behind it (November 2026) found that
AI-built interfaces look alike because every choice is the safe default; each rule below replaces one default.

## Choices

| Area | Use | Instead of |
|---|---|---|
| Type | IBM Plex Sans for text, IBM Plex Mono for numbers in tables, readouts and plot ticks. Bundled in `static/fonts/` (SIL OFL, `OFL.txt`) so the app works offline. Weights 400 and 600 only. | `system-ui` / Inter / Roboto, negative letter-spacing on big numbers |
| Colour | One dark ink accent for the chrome (`--accent` `#1d4e7a` light, `#8db3d9` dark). Bright colour only for data: the series palette and the in-band / below / above colours. Tinted neutrals (`--page` `#f3f4f5`, text `#16191d`; dark page `#13171a`). | Web-app blue, pure black / white, colour for decoration |
| Surfaces | Sections are separated by a 1 px rule and a heading (`.panel`). Frames only around viewports: plots, the 3-D view, the side-view schematic. | Bordered cards with shadows; cards inside cards |
| Corners | `--radius: 0`; buttons, inputs, tags 2 px; modals 3 px. Round only for spinners and the confidence dots. | 8–16 px everywhere, 999 px pills |
| Shadows | Only on things that float: tooltip, modal, toast, the phone drawer (`--shadow`). | Soft shadow on every card |
| Results | A one-sentence answer, then a results table (quantity, value, unit, note). Other tabs use `.kpis` as a ruled readout strip. | A row of big-number KPI tiles |
| Plots | Framed, inward major and minor ticks on all four sides, units in brackets (`Power [kW]`), square markers, axis titles at the axis end. Matches the mplhep (CMS style) PNG export. | Bottom-axis-only web charts, round markers, rounded legend swatches |
| Lists | Antenna types as two-letter codes (`OC`, `OG`, `CR`, `CS`, `CV`, `OS`, `FB`, `RF`, see `ANT_CODE` in `state.js`). Library entries are compact two-line rows with aligned numbers. Colour per type only inside plots that compare types. | A coloured dot on every row; progress bars for coverage |
| Header | Plain wordmark `beamdesign` and the version. | App-icon logo with a tagline |
| Labels | Labelled fields (`Band 25–40 W/m²`) or separate spans; sentence case; no tracked all-caps eyebrows. | `A · B · C` strings |
| Help | Equation links are a small `§` mark after the label. Notes are a footnote with a left rule. | Circled `i` buttons, tinted callout boxes with icons |
| Motion | Off by default (the Sankey flow animation is opt-in); transitions under 150 ms. | Animations on by default |

## Do not add

`system-ui` as the main font, `box-shadow` on sections, border radii above 3 px, gradient fills, glow, emoji,
new KPI tile rows, coloured status dots that do not encode a defined state, or a second accent colour.
