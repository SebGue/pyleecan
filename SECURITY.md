# Security policy

## Supported versions

The last minor version of pyleecan 2 gets the security fixes. Pyleecan 1 (branch `legacy`) is not maintained.

## Reporting a vulnerability

Report it privately, not in a public issue: in the *Security* tab of the repository, *Report a vulnerability*
(<https://github.com/Eomys/pyleecan/security/advisories/new>). Say what is affected, how to reproduce it, and its
consequences. The maintainers answer as soon as they can; the fix is released, then the advisory published with
credit to you if you wish.

## What to know when using pyleecan

- **Loading a file runs code it may hold.** A pyleecan file (`.json`) can hold a function given by its source (an
  input current, a law of a material), as in v1: it runs when the file is loaded. Load only the files of sources you
  trust, as you would run their scripts.
- The simulations start external programs (FEMM, Elmer, GMSH) found on the computer (`PATH`, `FEMM_DIR`) and write
  their files in the user folder (`pyleecan.USER_DIR`) or the folder given.
