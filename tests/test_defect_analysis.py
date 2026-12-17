"""Unit Tests for Defect Analysis Module.
======================================

Tests stacking fault analysis, lattice constant calculation, and self-annealing state.

Run with: pytest tests/test_defect_analysis.py -v
"""

import pytest

from xrd_analysis.methods.defect_analysis import (
    STANDARD_LATTICE_CONSTANT,
    STANDARD_PEAK_SEPARATION,
    WARREN_G_COEFFICIENT,
    AnnealingState,
    LatticeStatus,
    StackingFaultAnalyzer,
    StackingFaultSeverity,
    analyze_lattice,
    analyze_stacking_faults,
    calculate_lattice_constant,
    determine_annealing_state,
)


class TestConstants:
    """Tests for physical constants."""

    def test_standard_peak_separation(self):
        """Standard (111)-(200) separation should be ~7.132° (Calculated from SSOT)."""
        # 50.448 - 43.316 = 7.132
        assert STANDARD_PEAK_SEPARATION == pytest.approx(7.132, abs=0.001)

    def test_warren_coefficient(self):
        """Warren (1969, Ch. 13) coefficient for the (111)-(200) separation.

        Δ(2θ_200 − 2θ_111) = −(45√3/π²)(tanθ_200 + ½ tanθ_111) α, with the
        angles of strain-free Cu at Cu Kα1.
        """
        import math

        t111 = math.tan(math.radians(43.316 / 2))
        t200 = math.tan(math.radians(50.448 / 2))
        expected_G = -45 * math.sqrt(3) / math.pi**2 * (t200 + 0.5 * t111)
        assert WARREN_G_COEFFICIENT == pytest.approx(expected_G, rel=1e-4)
        assert WARREN_G_COEFFICIENT == pytest.approx(-5.288, abs=0.001)

    def test_warren_per_peak_shifts_add_up(self):
        """G is the (200) shift minus the (111) shift of Warren's per-peak formula.

        Δ(2θ)° = (90√3 α tanθ / π²) Σ, with Σ = +1/4 for (111), −1/2 for (200).
        """
        import math

        def shift(two_theta, sum_term, alpha):
            return (
                90
                * math.sqrt(3)
                * alpha
                * math.tan(math.radians(two_theta / 2))
                / math.pi**2
                * sum_term
            )

        alpha = 0.01
        d_sep = shift(50.448, -0.5, alpha) - shift(43.316, 0.25, alpha)
        assert d_sep == pytest.approx(WARREN_G_COEFFICIENT * alpha, rel=1e-9)

    def test_standard_lattice_constant(self):
        """Standard Cu lattice constant should be 3.6150 Å."""
        assert STANDARD_LATTICE_CONSTANT == 3.6150


class TestDocumentExample:
    """Test case from document 07 §3.3."""

    def test_document_example_stacking_fault(self):
        """Peaks at 43.38° and 50.38°: separation 7.00°, 0.132° below strain-free Cu.

        α = −0.132 / G = 0.132 / 5.288 = 2.50 % (Warren 1969, with the tanθ terms).
        """
        result = analyze_stacking_faults(43.38, 50.38)

        assert result.peak_separation_deg == pytest.approx(7.00, abs=1e-9)
        assert result.deviation_deg == pytest.approx(7.00 - 7.132, abs=1e-9)
        assert result.alpha_percent == pytest.approx(2.496, abs=0.001)
        assert result.severity == StackingFaultSeverity.SEVERE


class TestStackingFaultAnalysis:
    """Tests for stacking fault analyzer."""

    def test_normal_copper_no_sf(self):
        """Standard peak positions should give ~0 stacking faults."""
        # Standard positions: 43.297° and 50.433°
        result = analyze_stacking_faults(43.297, 50.433)

        assert result.peak_separation_deg == pytest.approx(7.136, abs=0.01)
        assert result.alpha_probability < 0.01
        assert result.severity == StackingFaultSeverity.NORMAL
        assert not result.sps_warning

    def test_sps_warning_triggered(self):
        """Peak separation < 7.0° should trigger SPS warning."""
        # Simulate peaks closer together
        result = analyze_stacking_faults(43.5, 50.4)

        assert result.peak_separation_deg < 7.0
        assert result.sps_warning

    def test_severity_classification(self):
        """Test severity classification thresholds."""
        # Create analyzer
        analyzer = StackingFaultAnalyzer()

        # Normal case
        result = analyzer.analyze(43.297, 50.433)
        assert result.severity == StackingFaultSeverity.NORMAL


class TestLatticeConstantAnalysis:
    """Tests for lattice constant analysis."""

    def test_standard_111_lattice(self):
        """Standard (111) peak should give a ≈ 3.615 Å."""
        # Standard 2θ(111) = 43.297°
        a = calculate_lattice_constant(43.297, (1, 1, 1))

        assert abs(a - 3.615) < 0.005

    def test_high_angle_311_preferred(self):
        """High angle (311) peak at 89.93° should give accurate a."""
        a = calculate_lattice_constant(89.931, (3, 1, 1))

        # Should be close to standard
        assert abs(a - 3.615) < 0.005

    def test_lattice_status_determined(self):
        """Lattice constant analysis should determine status."""
        result = analyze_lattice(43.297, (1, 1, 1))

        # Status should be determined (not None or error)
        assert result.status in [LatticeStatus.NORMAL, LatticeStatus.MINOR_EXPANSION]
        assert result.lattice_constant > 3.6

    def test_lattice_expansion_detected(self):
        """Shifted peak should show lattice expansion."""
        # Shift to lower angle (larger d, larger a)
        result = analyze_lattice(43.15, (1, 1, 1))

        assert result.lattice_constant > STANDARD_LATTICE_CONSTANT


class TestSelfAnnealingState:
    """Tests for self-annealing state machine."""

    def test_as_deposited(self):
        """< 1 hour should be AS_DEPOSITED."""
        state, note = determine_annealing_state(0.5)

        assert state == AnnealingState.AS_DEPOSITED
        assert "As-deposited" in note or "7" in note

    def test_partial_annealing(self):
        """1-24 hours should be PARTIAL."""
        state, note = determine_annealing_state(12)

        assert state == AnnealingState.PARTIAL

    def test_annealed(self):
        """1-7 days should be ANNEALED."""
        state, note = determine_annealing_state(48)  # 2 days

        assert state == AnnealingState.ANNEALED

    def test_stable_state(self):
        """> 7 days should be STABLE."""
        state, note = determine_annealing_state(200)  # > 7 days

        assert state == AnnealingState.STABLE
        assert "Stable" in note or "stable" in note.lower()

    def test_unknown_when_none(self):
        """None sample_age should be UNKNOWN."""
        state, note = determine_annealing_state(None)

        assert state == AnnealingState.UNKNOWN


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
