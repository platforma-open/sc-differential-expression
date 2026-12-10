---
"@platforma-open/milaboratories.sc-differential-expression": patch
"@platforma-open/milaboratories.sc-differential-expression.workflow": patch
"@platforma-open/milaboratories.sc-differential-expression.model": patch
"@platforma-open/milaboratories.sc-differential-expression.ui": patch
"@platforma-open/milaboratories.sc-differential-expression.kind": patch
---

- Memory for the Wilcoxon test follows the size of the counts data: small datasets no longer reserve 32 GiB per comparison and start sooner, and large ones get the memory they need
- Small bug fixes and improvements
