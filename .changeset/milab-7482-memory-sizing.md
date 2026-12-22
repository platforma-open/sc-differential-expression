---
"@platforma-open/milaboratories.sc-differential-expression": patch
"@platforma-open/milaboratories.sc-differential-expression.workflow": patch
"@platforma-open/milaboratories.sc-differential-expression.model": patch
"@platforma-open/milaboratories.sc-differential-expression.ui": patch
"@platforma-open/milaboratories.sc-differential-expression.kind": patch
---

- Wilcoxon comparisons keep the 32 GiB minimum and request more memory as the counts file grows.
- On supported queues, the Wilcoxon test retries up to twice after running out of memory, doubling the request each time
- Small bug fixes and improvements
