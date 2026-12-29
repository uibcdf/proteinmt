"""Compact IPython text for large reports, without importing a notebook runtime."""


def _summary(printer, report, **fields):
    """Show only the scalar context and counts chosen by the report."""
    details = ", ".join(f"{name}={value!r}" for name, value in fields.items())
    printer.text(f"{type(report).__name__}({details})")
