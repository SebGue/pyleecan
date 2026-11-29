# pyleecan migration tool

Converts code using pyleecan v1 (scripts, functions, tests, notebooks) to v2. It needs
neither pyleecan v1 nor v2, and does not run the code it converts.

```
uvx --from "git+https://github.com/Eomys/pyleecan#subdirectory=tools/migration" pyleecan-migrate my_code/
```

Nothing is written without `--write`. What cannot be converted safely is reported;
`pyleecan-migrate --guide` explains what to do with the report, for people and AI
agents.

The folder also holds the scripts building the tables of the v2 switch
(`build_name_map.py`, `build_migration_map.py`), not part of the tool.
