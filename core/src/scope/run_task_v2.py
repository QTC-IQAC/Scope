"""Uses the canonical runner for callers of the former scope.run_task_v2 module."""

import sys
from scope import run_task as _runner

# Both import paths resolve to the same module and share its helpers.
sys.modules[__name__] = _runner
