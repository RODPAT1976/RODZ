# RODZ

RODZ is a personal build of [Orca-Flashforge / Flash Studio](https://github.com/FlashForge/Orca-Flashforge)
(itself based on OrcaSlicer, Bambu Studio and PrusaSlicer), with its own branding and these additions:

- **Non-planar top surfaces.** Tick *Non-planar top surfaces* in the print settings (Quality page) or per object.
  The top layers bend to follow curved tops, so the nozzle rides up and down within a layer and curved tops come
  out smooth instead of stepped. The bend is limited by a maximum slope and a maximum height change to keep the
  print head clear; measure your print head before raising them. The G-code preview shows the bent layers.
- **RODZ presets for the Flashforge AD5X:** PLA and PETG on the textured PEI plate, and print settings for the
  0.25, 0.4 and 0.6 mm nozzles, each with a non-planar variant.
- Settings are stored in their own folder (`%APPDATA%\RODZ` on Windows), separate from Flash Studio.

Wi-Fi sending uses FlashForge's closed-source network module, which is not part of this source code.
On Windows, RODZ uses the copy installed with Flash Studio if it finds one.

Like the projects it is based on, RODZ is licensed under the GNU Affero General Public License v3 (see LICENSE.txt).
Windows builds are made by the "Build RODZ for Windows" GitHub workflow in this repository.

---

# Orca-Flashforge
Orca-Flashforge is an open source slicer for FDM printers.

# How to compile
- Windows 64-bit  
  - Tools needed: Visual Studio 2022, CMake, Git, Strawberry Perl.
  - Run `build_release.bat` in `x64 Native Tools Command Prompt for VS 2022`

- Mac 64-bit  
  - Tools needed: Xcode, CMake, Git, gettext, Automake, Perl
  - run `build_release_macos.sh`

# License
Orca-Flashforge is licensed under the GNU Affero General Public License, version 3. Orca-Flashforge is based on Orca Slicer by SoftFever.

Orca Slicer is licensed under the GNU Affero General Public License, version 3. Orca Slicer is based on Bambu Studio by BambuLab.

Bambu Studio is licensed under the GNU Affero General Public License, version 3. Bambu Studio is based on PrusaSlicer by PrusaResearch.

PrusaSlicer is licensed under the GNU Affero General Public License, version 3. PrusaSlicer is owned by Prusa Research. PrusaSlicer is originally based on Slic3r by Alessandro Ranellucci.

Slic3r is licensed under the GNU Affero General Public License, version 3. Slic3r was created by Alessandro Ranellucci with the help of many other contributors.

The GNU Affero General Public License, version 3 ensures that if you use any part of this software in any way (even behind a web server), your software must be released under the same license.

Orca-Flashforge includes a pressure advance calibration pattern test adapted from Andrew Ellis' generator, which is licensed under GNU General Public License, version 3. Ellis' generator is itself adapted from a generator developed by Sineos for Marlin, which is licensed under GNU General Public License, version 3.

The flashforge networking plugin is based on non-free libraries from FlashForge. It is optional to the Orca-Flashforge and provides extended functionalities for FlashForge printer users.
