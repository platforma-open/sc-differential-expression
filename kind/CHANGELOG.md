# @platforma-open/milaboratories.sc-differential-expression.kind

## 1.0.1

### Patch Changes

- b5323bb: - Wilcoxon comparisons keep the 32 GiB minimum and request more memory as the counts file grows.
  - On supported queues, the Wilcoxon test retries up to twice after running out of memory, doubling the request each time
  - Small bug fixes and improvements
