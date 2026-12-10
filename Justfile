# SPDX-License-Identifier: MPL-2.0
# Task runner (estate standard: just, never Make).

test:
    julia --project=. -e 'using Pkg; Pkg.test()'

instantiate:
    julia --project=. -e 'using Pkg; Pkg.instantiate()'
