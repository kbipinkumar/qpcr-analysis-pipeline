"""Cosmetic layout parameters for optional summary and protocol diagrams."""

from dataclasses import dataclass


@dataclass(frozen=True)
class LayoutParams:
    """Cosmetic layout parameters for charts and diagrams (cosmetic only, no analytical effect)."""

    max_categories_per_chart: int = 12
    control_chart_dpi: int = 240
    cycle_diagram_dpi: int = 240
    oligo_bar_group_span: float = 0.78  # Total x-axis span occupied by a group of bars in oligo plots
    oligo_bar_max_width: float = 0.22   # Maximum width of a single bar in oligo plots


DEFAULT_LAYOUT_PARAMS = LayoutParams()
