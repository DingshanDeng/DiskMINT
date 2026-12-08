"""``python -m diskmint ...`` = the ``diskmint`` command (see :mod:`diskmint.cli`)."""

import sys

from .cli import main

sys.exit(main())
