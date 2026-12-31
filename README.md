# LIGHTCONE 0.2.0 downloads

[Full source and documentation](https://github.com/nazeeh111/LIGHTCONE/tree/8ee7d2f3e1ea45936f35a1b14a72689294b9060d) | [Method and results](https://github.com/nazeeh111/LIGHTCONE/blob/8ee7d2f3e1ea45936f35a1b14a72689294b9060d/papers/LIGHTCONE.pdf)

- **LIGHTCONE.html** opens as a local, standalone laboratory with embedded field data, material and quantum controls, electrical solver and thermal evidence. Save it to disk and open it in a current desktop browser.
- **lightcone_engine-0.2.0.tar.gz** is the portable Python source distribution. Build using Python 3.11 or later and a C++20 compiler.
- **The native wheel** targets arm64 macOS. It was built on macOS 27.3 with a deployment target of 27.2. It is an unsigned research build. Rebuild from source if the target differs.
- The SHA256SUMS file and manifest identify the source revision and all three downloads. Run `shasum -a 256 -c SHA256SUMS` from the extracted directory.

Use [the normal checkout](https://github.com/nazeeh111/LIGHTCONE) for the code, test suite, proof driver and full verification tools. Numerical operator archives are separate. LIGHTCONE is licensed under AGPL-3.0-or-later. Public Sans is licensed under OFL 1.1.
