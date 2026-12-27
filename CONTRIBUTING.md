# Working on GEMS

Use English for code, comments, examples and documentation. Keep new engines behind the existing network and cut interface. For a new move, specify its domains, admissibility conditions and numerical guarantees. Include a small instance with an independently computed optimum.

Increment the patch version once per correction request with the following command. A request containing several fixes takes one increment.

```sh
python3 tools/bump_patch.py "Describe the fix"
```

Rebuild and run CTest and the MEX tests. Verify the version printed by the wrapper against the release. Package source files only. Preserve hidden configuration files including the GitHub workflow.
