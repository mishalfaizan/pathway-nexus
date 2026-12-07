# Validation and known limitations
Local test suite exercises convergence, signed conflict, hypergeometric/BH, demo API, invalid inputs, and all four mocked connector responses. Mocks are not live integration tests. Network/DNS is unavailable in the build environment; frontend dependency installation and browser rendering not verified. Run CI before deployment.

Live smoke test in Codespaces:
1. `curl -f 'http://localhost:8000/api/v1/entities/search?q=EGFR'` should return P00533 among human results; confirm actual source fields and identifier mapping.
2. `curl -f http://localhost:8000/api/v1/target/ENSG00000146648` should return EGFR and disease associations; check schema against current GraphQL docs.
3. POST network live with P00533; confirm Reactome human memberships against original records. OmniPath should warn when disabled.
4. After resource permissions are approved, set allowlist, restart, repeat downstream and upstream requests; compare edges and signs against upstream records. Verify references and resource attribution. No expected fixed edge count because source content changes.
5. Run demo and verify shared PIK3R1 and AKT1 for depth 2, inspect edges, export JSON/CSV/PNG. Verify no demo records enter live responses.
6. Benchmark known pathways, mapping precision, direction/sign fidelity and partial-result handling before scientific publication. Validate perturbation against experimental data; no safety score yet.
