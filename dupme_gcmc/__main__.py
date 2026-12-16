"""Allow running the engine via `python -m dupme_gcmc <subcmd> [config]`."""
from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
