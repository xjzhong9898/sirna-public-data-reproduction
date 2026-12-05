# Validation record

Local validation date: 2026-12-04. Python 3.12.0 on Windows, with the pinned
scientific package versions recorded in `requirements.txt`. The RNA-seq run
reused the existing task-specific dependency directory; a fresh full install
and remote GitHub Actions run were not performed in this session.

| Check | Result |
| --- | --- |
| Skill frontmatter/name validator | Passed |
| Offline numerical, integrity, path and input tests | 14 passed |
| Full CytosolQuant example from 7 cached source matrices | Completed |
| Full RNA-seq example from 32 quant files + annotation | Completed |
| Comparison to original completed analyses | 64 numeric checks passed |
| Live HTTPS acquisition | 34,102-byte source file downloaded and verified |
| Generated plots | 4 figures inspected; no clipped labels observed |

The numerical comparison covers dose-model and baseline MAE, bootstrap bounds,
tested gene count, all six RNA-seq contrasts' sample/DEG counts and target
effects, and the direct high-dose target contrast. The first sequence's
high-quality bootstrap interval still includes zero. The RNA-seq sensitivity
plot retains the weaker-response parent subgroup.

Download verification checks byte size and SHA256, Git blob hashes where
available, and gzip CRC. Offline tests also exercise corrupt content, failed
downloads, preserved invalid caches, budget limits, path traversal, fresh
output refusal, integer count requirements and sample alignment.

Portability scope: scripts use standard path handling and provide Windows,
macOS and Linux installation commands. Full public-data runs were executed on
Windows only. The GitHub workflow is included for offline checks after upload;
its remote status will be visible in the uploaded repository.

The release excludes candidate/supervisor information, local user paths,
credentials, downloaded matrices/annotation, article PDFs, vendored packages and
run outputs. Publication remains a separate user action.
