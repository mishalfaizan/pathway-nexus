# Pathway Nexus — v0.1.0 research MVP

Browser-based human molecular network analysis. This is a first implementation of the larger SRS, not a finished drug discovery or safety prediction platform. No clinical use.

## Start in GitHub Codespaces
1. Extract this archive. Create an empty private GitHub repository named `pathway-nexus`. Upload the **contents** of the extracted folder (including dotfiles) using Git or GitHub Desktop. Review ownership and data licences before making it public.
2. On GitHub select Code → Codespaces → Create codespace on main. The devcontainer installs Python and Node dependencies. Use two terminals:
   ```bash
   cd backend
   python -m uvicorn app.main:app --host 0.0.0.0 --port 8000
   ```
   ```bash
   cd frontend
   npm run dev
   ```
3. Open port 5173 in the Ports panel; keep ports private while developing. Open synthetic demo to test the graph without external services. The API documentation is `/docs` on the backend port (or proxied via 5173).
4. Search EGFR and ERBB2 separately, add reviewed human proteins, select depth and direction, and run live analysis. Reactome memberships are retrieved independently of the causal graph. Open Targets disease evidence is available for a uniquely mapped Ensembl gene. If a source fails, warnings appear; there is no fabricated fallback.
5. To enable causal edges, review OmniPath underlying resource terms, then set `OMNIPATH_RESOURCES` to a comma-separated list of explicitly approved resource names in the backend terminal before restarting it. The connector also requests the commercial filter and rejects rows with any resource outside the allowlist. Empty is deliberately disabled. See docs/licensing.md.

## Local development
Python 3.12 and Node 22 recommended. Create a Python virtual environment, install `pip install -r backend/requirements.txt`, then run the same two commands above. Docker alternative:
```
docker build -t pathway-nexus .
docker run --rm -p 8000:8000 pathway-nexus
```
Open http://localhost:8000. Supply reviewed resource allowlist with `-e OMNIPATH_RESOURCES=...` only if permitted.

## Public deployment (zero-budget target)
Use a GitHub repository and Render Docker web service. Choose Free if available, connect repository, use root Dockerfile, health check `/api/v1/health`, no persistent disk, leave OmniPath disabled until permissions are reviewed. Alternatively import render.yaml via Blueprint and confirm plan before deploying. Render assigns an HTTPS URL. No separate static frontend is required. Free services may sleep, throttle or exhaust quotas; do not enable billing automatically. Codespaces is a development environment, not permanent public hosting. See https://render.com/docs/free and https://docs.github.com/en/codespaces/troubleshooting/troubleshooting-included-usage .

## User guide
- Add up to ten distinct UniProt accessions using live search. Gene symbols and protein names are supported; drug and metabolite search are future work.
- Upstream mode reverses traversal, never biological edge direction. Depth is 1–3; graph is capped at 500 nodes/1000 edges, frontier 100. Partial results may underestimate convergence.
- Amber nodes are reachable from/to multiple seeds. Inspect any node or edge by clicking. Edge records expose provider, resources and reported references. Unknown/conflicting signs are not propagated.
- Pairwise Jaccard compares reachable node sets excluding each seed itself; undefined when both sets empty. Centrality is calculated on the retrieved directed subgraph, not whole biology.
- Download JSON (full provenance), CSV (edges only), PNG (rendered graph). Demo exports are named demo. No SVG export yet.
- Experimental inhibition button computes bounded signed reachability, not biological response magnitude or safety. Enrichment API accepts mapped gene lists, measured background and gene sets. No omics upload UI or clinical advice.
- Projects are session-only; no accounts or persistent research storage yet. Do not enter identifiable patient data.

## Testing
`cd backend && python -m pytest -q`; `cd frontend && npm install && npm run build` (from repository root). CI runs both. See docs/validation.md for live tests. Dependency ranges are not a lockfile; generate and commit lockfiles after installation for reproducible deployments.

## Integration
Same-origin API under `/api/v1/`; OpenAPI `/openapi.json`, Swagger `/docs`. Link to deployed URL from existing website. For cross-origin integration use your own backend proxy or add explicitly reviewed CORS allowlist and authentication. No wildcard CORS. No external AI calls. See docs/api.md and docs/roadmap.md.

## Ownership
Source-code licence intentionally not selected: owner must select terms before distributing. External databases retain their own terms. This archive contains no bulk third-party datasets.
