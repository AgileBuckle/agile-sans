# Agile Sans
Agile Sans is a font primarily developed off the handwriting of Agile. This font was created using [Handwrite](https://github.com/builtree/handwrite) and then edited in [FontForge](https://fontforge.org/en-US/). Feel free to contribute to this font.
## Contributing
All I ask is that any changes you make to this font be uploaded back to this GitHub repo. All changes are welcome as long as the orignal essence of the font is kept. At this point these are the following goals...
- [ ] Fix kerning and other character spacing.
- [ ] Make the characters more rounded and even.
- [ ] Expand the glyph set.
- [x] Make the font variable in weight and spacing. (First version, see below. Light and Bold are generated, not hand-drawn.)
## Variable font
The `variable` folder has the variable version as `.ttf` (desktop) and `.woff2` (web). It installs as "Agile Sans Variable", so it can sit beside the original.

| Axis | Range | Default | What it does |
| --- | --- | --- | --- |
| `wght` | 300 to 700 | 400 | Light to Bold. 400 is the original drawing. |
| `SPAC` | -50 to 100 | 0 | Adds this many units (1/1000 em) to the width of each character. |

```css
@font-face {
  font-family: "Agile Sans Variable";
  src: url("AgileSans[SPAC,wght].woff2") format("woff2");
  font-weight: 300 700;
}
h1 { font-family: "Agile Sans Variable"; font-weight: 650; font-variation-settings: "SPAC" 20; }
```
### Rebuilding
The variable font is generated from `AgileSans.otf`. After editing `AgileSans.sfd`, export a new `AgileSans.otf` and run:
```sh
pip install -r scripts/requirements.txt
python scripts/build_variable.py
```
The strength of Light and Bold is set by the constants at the top of the script.
