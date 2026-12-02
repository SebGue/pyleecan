# pyleecan migration tool

Converts code using pyleecan v1 (scripts, functions, tests, notebooks) to v2. It needs
neither pyleecan v1 nor v2, and does not run the code it converts.

```
uvx --from "git+https://github.com/Eomys/pyleecan#subdirectory=tools/migration" pyleecan-migrate my_code/
```

Nothing is written without `--write`. What cannot be converted safely is reported;
`pyleecan-migrate --guide` explains what to do with the report, for people and AI
agents.

Tutorial (`.h5` files, user classes and the scripts using them):
`tutorials/tuto_migration_v1.ipynb`.

`name_map.csv` gives the v1 and v2 paths of every file. The scripts that built the
tables and the switch are in the tag `v2-before-switch`.
