"""Cosmetic layout parameters for optional summary and protocol diagrams."""

from dataclasses import dataclass


@dataclass(frozen=True)
class LayoutParams:
    """Cosmetic layout parameters for charts and diagrams (cosmetic only, no analytical effect)."""

    max_categories_per_chart: int = 12
    control_chart_dpi: int = 240
    cycle_diagram_dpi: int = 240


DEFAULT_LAYOUT_PARAMS = LayoutParams()
