**Font scaling replaced by `UI_SCALE` (2026-12-08)**

`SCALE_FONTS`, `FONT_SCALE_FACTOR` and `DEFAULT_FONT_SIZE` are dropped.  They are no longer read, and there is no
conversion or notice; any values left in a user's preferences file are ignored (and still work if the user rolls
back to IGV 2.X).  A single preference, `UI_SCALE` (integer, default 1), is read once in `Main.main` and, on Linux
only, applied as the `sun.java2d.uiScale` system property, so the whole UI scales rather than just fonts.

- Linux only.  On Windows and macOS Java follows the system display scaling, which is the way to enlarge the UI
  there.
- The property is read in the static initializer of `SunGraphicsEnvironment`, so it has to be set before any AWT
  graphics class loads.  Preferences are therefore loaded without touching AWT (the old DPI-derived default for
  `FONT_SCALE_FACTOR` in `PreferencesManager.init` is gone).
- A value of 1 means "leave Java alone"; the property is only set for other values.
- The scale is absolute: it replaces the scale Java detects from the desktop rather than multiplying it.  Java on
  Linux normally detects 1, so this only matters with `GDK_SCALE` or GNOME integer scaling.  Accepted.
- A `-Dsun.java2d.uiScale` on the command line or in `java_arguments` takes precedence (on any platform).
- Integer, because the stock JDK 21 on Linux truncates the property to an integer
  (`X11GraphicsDevice.initScaleFactor`).
- The default font size is now the constant `FontManager.DEFAULT_SIZE` (10).  Sessions saved by a user with a
  non-default `DEFAULT_FONT_SIZE` omitted `fontSize` for tracks at that size; those tracks now open at 10.

- `DEFAULT_FONT_FAMILY` is hidden (no row in the Preferences window).  `FontManager` uses it only when the user
  has set it explicitly; otherwise IGV-drawn text is derived from the look and feel font (`Label.font`), so it
  matches the rest of the UI.

- `DEFAULT_FONT_ATTRIBUTE` (hidden, font style for fonts requested by size only) is removed.  Nothing in the
  application set it; `FontManager.getFont(size)` is now always plain.  `FontChooser2`, apparently its intended
  editor and not referenced anywhere, is deleted.
- Hardcoded `new Font(...)` calls now go through `FontManager`, at their original size and style: section labels
  in `PreferencesEditor`, `VersionUpdateDialog`, `SimpleFormDialog`, `LoginDialog`, the remove button in
  `SampleFilterDialog`, the band labels in `CytobandRenderer`, and the initial font in `SVGGraphics`.
- SVG export: `SVGGraphics` writes the font name as `font-family`.  That used to be Arial, available nearly
  everywhere; it is now the theme font, which another platform may lack.  The name is therefore quoted and
  followed by a generic fallback, `font-family: '<name>', sans-serif`.

***Anti-aliasing (`ENABLE_ANTIALIASING`)***

The preference ("Enable anti-aliasing", General tab, default on) now applies the same way on every platform.
Previously `IGVPreferences.getAntiAliasing()` returned false on Linux unless the user had set the preference
explicitly, so Linux was effectively off by default while the Preferences window showed the box ticked.

- The Linux special case came from commit `0ffbbf57a` (January 2019, issue #621): a CentOS 7 user found 2.4.16
  slower than 2.3, and turning anti-aliasing off sped up their script by 70%.  The same commit restricted
  anti-aliasing to text only; before it, graphics were anti-aliased too, the more likely cause of the slowdown.
  The Linux default was never re-examined against text-only smoothing.  Nothing in the issue mentions remote X.
- No detection of remote X displays was added.  It would be a heuristic (`DISPLAY`, `SSH_CONNECTION`) against a
  performance problem that has not been confirmed with the current code, and running IGV over remote X is rare.
  If a slowdown resurfaces on some Linux installs, the user can untick the preference.
- The preference affects only text IGV draws itself (`RenderContext`, track names, ruler, cytoband and attribute
  header panels, legend, color panel, heatmap scale dialog).  Several places turn anti-aliasing on unconditionally
  (`SnapshotUtilities`, feature labels in `IGVFeatureRenderer`, `BaseRenderer`, `LoadingGlassPane`, the circular
  view).
- Java's default for custom-drawn text is not anti-aliased on Windows and Linux (from knowledge of Java 2D, not
  run), while Swing components are smoothed using the desktop font settings.  On, therefore, is what matches the
  rest of the UI.  On macOS text is always smoothed regardless of the hint (measured: identical output with the
  hint unset, off and on), so the preference has no effect there.
- Possible refinement, not done: apply the desktop's own text hints (`awt.font.desktophints`, for example LCD
  sub-pixel smoothing) instead of the generic "on", so track text renders exactly like menu text.

The remainder of this note is the survey of the old behavior, kept for reference.

---

**Font scaling (`SCALE_FONTS`): current state, for a future redesign**

***Background***

Written 2026-12-03.  `SCALE_FONTS` ("Scale fonts. Useful for some high-resolution screens.", General tab) and its
companion `FONT_SCALE_FACTOR` date from the early days of HiDPI screens, when Java did not always scale the UI
itself.  Whether they are still needed is debatable, and the implementation is inconsistent.  The decision was to
redesign this later; this note records the survey so that work can start without redoing it.  Nothing was changed.

***What it does***

The preference is read once, at startup, in `Main.java` (look-and-feel setup), hence "REQUIRES RESTART":

```java
if (prefMgr.getAsBoolean(SCALE_FONTS)) {
    float scaleFactor = prefMgr.getAsFloat(FONT_SCALE_FACTOR);
    FontManager.scaleFontSize(scaleFactor);
} else if (prefMgr.hasExplicitValue(DEFAULT_FONT_SIZE)) {
    int fs = prefMgr.getAsInt(DEFAULT_FONT_SIZE);
    FontManager.updateSystemFontSize(fs);
}
```

When on, `FontManager.scaleFontSize(sf)` does two things:

1. Swing defaults: every look-and-feel default whose key contains "font" is replaced by a copy with its size
   multiplied by the factor, so menus, buttons, labels and dialogs grow.
2. IGV-drawn text: the factor is stored in a static field, and both `FontManager.getFont(...)` overloads multiply
   the requested size by it.  About 48 call sites go through `getFont`, including track names
   (`AbstractTrack`, via the track's `fontSize`).

When off (the default) neither happens.  Instead an explicitly set `DEFAULT_FONT_SIZE` is applied to the Swing
defaults as an absolute size (`FontManager.updateSystemFontSize`).

***The scale factor default is computed***

`preferences.tab` lists `FONT_SCALE_FACTOR` with a default of 1, but `PreferencesManager.init` overrides it
("Special override -- maintains backward compatibility"): unless the 2.3 defaults give a value other than "1", the
default becomes `max(1, Toolkit.getScreenResolution() / Globals.DESIGN_DPI)`, with `DESIGN_DPI` = 96.  A value the
user sets explicitly still wins.  `Main` computes the same ratio a second time only to log it.

***Inconsistencies***

- `FontManager.getDefaultFont()` is built directly from `DEFAULT_FONT_SIZE` and ignores the scale factor.  Four
  call sites, including `DataPanelContainer`, `ArcRenderer` and `MutationRenderer`.
- Hardcoded `new Font(...)` is never scaled: `CytobandRenderer`, `LoginDialog`, `SimpleFormDialog`,
  `VersionUpdateDialog`, `SampleFilterDialog`, `SVGGraphics`, and the label font in `PreferencesEditor` itself.
- Only fonts scale.  Row heights, track heights, icons and fixed pixel layouts do not, so larger text can clip or
  crowd.
- The `else if` means that with `SCALE_FONTS` on, an explicit `DEFAULT_FONT_SIZE` no longer reaches the Swing
  defaults.  The two preferences are alternatives rather than composable.
- Sizes are truncated with `(int)` in both `getFont` and `scaleFontSize`, so 1.25 on an 11 pt font gives 13.
- `getFont` caches by family, attribute and scaled size, and the factor is set once at startup, so there is no
  path for changing it live.

***Is it still needed?  (not verified)***

Java has scaled the whole UI itself on HiDPI screens since Java 9, and IGV requires 21.  The expectation is that on
Windows and macOS `getScreenResolution()` no longer exceeds 96, so the computed factor is 1 and the checkbox does
nothing unless the user also edits the factor.  This was not run on either platform to confirm.

Linux is the case to check before removing anything.  Java does not pick up fractional desktop scaling there by
default, so this preference may be some users' only in-app way to get larger text (the alternatives being
`GDK_SCALE` or `-Dsun.java2d.uiScale`, which are integer-only on Linux).

***Questions for the redesign***

- Remove both preferences, or keep a single user-facing "UI scale" or "font scale" that works without the checkbox?
- If font scaling stays, should it route every font through `FontManager` (fixing `getDefaultFont` and the
  hardcoded fonts), and should it compose with `DEFAULT_FONT_SIZE`?
- Would `sun.java2d.uiScale` set from `igv.sh` / `java_arguments` cover the Linux case, scaling layout and icons
  as well as text?
- Is the computed-default override in `PreferencesManager.init` still wanted?
