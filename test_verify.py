import ast
import os
import pytest
import verify_zero_float as vzf

def test_strict_zero_float_ast_audit():
    path = os.path.abspath(vzf.__file__)
    with open(path, "r", encoding="utf-8") as f:
        tree = ast.parse(f.read(), filename=path)
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            pytest.fail(f"Forbidden float literal {node.value} at line {node.lineno}")
        if isinstance(node, ast.Name) and node.id in {"float", "numpy", "np", "scipy"}:
            pytest.fail(f"Forbidden floating-point identifier '{node.id}' at line {node.lineno}")

def test_all_ten_exact_certificates():
    res = vzf.run_all_certificates()
    assert len(res) == 11  # 10 certs + CERT_SHA256
    assert res["cert_1_roots_and_isotropy"]["o4_4th_isotropy"] is True
    assert res["cert_2_classification_os_rp_triality"]["zero_straddling_len4_unique_wf4_orbit"] == "P_tet"
    assert res["cert_2_classification_os_rp_triality"]["rhombus_O_beta_rp_counterexample_verified"] is True
    assert res["cert_3_spherical_bianchi_defect"]["analytic_delta_c_F3_comm"] == "-1/96"
    assert res["cert_4_su2_all_orbits_and_z4"]["TET"]["cF3_comm"] == "0"
    assert res["cert_4_su2_all_orbits_and_z4"]["overdetermined_4config_exact"] is True
    assert res["cert_5_su3_universality"]["SU3_TET_4config_cF3_zero"] is True
    assert res["cert_6_spatially_varying_magnus"]["magnus_4configs_exact_zero_residual"] is True
    assert res["cert_7_nonabelian_optical_decoupling_2jet"]["TET_Popt_b3_zero"] is True
    assert res["cert_8_exact_propagator_equivalence"]["exact_all_orders_M_tet_eq_3_M_tri_Qi"] is True
    assert res["cert_9_nogo_and_6link_planar"]["two_cell_zero_locus"] == "-1/6"
    assert res["cert_9_nogo_and_6link_planar"]["a2_hex_4config_exact"] is True
    assert res["cert_10_constant_f4_isotropy"]["exact_O4_F4_identity"] is True
