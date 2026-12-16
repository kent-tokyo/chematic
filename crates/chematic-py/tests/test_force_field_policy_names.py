"""Python configuration exposes the same stable names as the Rust policy."""

import chematic
import pytest


@pytest.mark.parametrize('policy', [
    'mmff94_bond_angle_strict',
    'mmff94_with_uff_fallback',
    'uff_only',
    'dreiding',
    'none',
])
def test_force_field_policy_round_trip(policy):
    config = chematic.PipelineV2Config.safe(
        force_field=policy, stereo_policy='ignore', ring_torsion_policy='fail_closed',
    )
    assert config.force_field_policy == policy
