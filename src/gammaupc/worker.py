from __future__ import annotations

import traceback
from multiprocessing.connection import Connection
import numpy as np


def worker_main(conn: Connection) -> None:
    """
    Worker process entry point.

    This process owns one independent Fortran gammaUPC state. Commands are
    request/response dictionaries sent by ``GammaUPC._request``; each response
    must contain ``ok`` and, on success, usually a ``value``.
    """
    try:
        from . import _gammaupc
        api = _gammaupc.gamupc_api

        # Keep the worker protocol intentionally simple and pickle-friendly:
        # plain dictionaries in, plain dictionaries or NumPy arrays out.
        while True:
            try:
                msg = conn.recv()
            except EOFError:
                break

            try:
                cmd = msg["cmd"]

                if cmd == "close":
                    conn.send({"ok": True})
                    break

                elif cmd == "init":
                    api.gamupc_set_charge_formfactor(bool(msg["use_charge_formfactor"]))
                    api.gamupc_set_neutron_tagging(
                        int(msg["tag1"]), int(msg["tag2"]), bool(msg["conj_sum"]), float(msg["sigma"])
                    )
                    api.gamupc_set_glauber_mc(bool(msg["glauber_mc"]))
                    api.gamupc_set_proton_FF_correction(bool(msg["proton_FF_correction"]))
                    api.gamupc_set_beams(
                        float(msg["ebeam1"]),
                        float(msg["ebeam2"]),
                        int(msg["a1"]),
                        int(msg["z1"]),
                        int(msg["a2"]),
                        int(msg["z2"]),
                    )
                    conn.send({"ok": True})

                elif cmd == "get_beams":
                    ebeam1, ebeam2, a1, z1, a2, z2 = api.gamupc_get_beams()
                    conn.send(
                        {
                            "ok": True,
                            "value": {
                                "ebeam1": float(ebeam1),
                                "ebeam2": float(ebeam2),
                                "a1": int(a1),
                                "z1": int(z1),
                                "a2": int(a2),
                                "z2": int(z2),
                            },
                        }
                    )

                elif cmd == "get_nuclear_info":
                    name_ = msg["name"]
                    name = name_.ljust(5)
                    A, Z, R, aa, w = api.gamupc_get_nuclear_info(name)
                    conn.send(
                        {
                            "ok": True,
                            "value": {
                                "A": int(A),
                                "Z": int(Z),
                                "R": float(R),
                                "aa": float(aa),
                                "w": float(w),
                            },
                        }
                    )

                elif cmd == "flux_pp":
                    val = api.gamupc_flux_pp(
                        float(msg["x1"]),
                        float(msg["x2"]),
                        bool(msg["force_pnohad1"]),
                    )
                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "flux_pp_vec":
                    x1 = np.asarray(msg["x1"], dtype=np.float64)
                    x2 = np.asarray(msg["x2"], dtype=np.float64)

                    if x1.shape != x2.shape:
                        raise ValueError(f"x1 and x2 must have the same shape, got {x1.shape} and {x2.shape}")

                    out = api.gamupc_flux_pp_vec(
                        x1,
                        x2,
                        bool(msg["force_pnohad1"]),
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})
                

                elif cmd == "flux_pa_hardsphere":
                    val = api.gamupc_flux_pa_hardsphere(
                        float(msg["x1"]),
                        float(msg["x2"]),
                        bool(msg["force_pnohad1"]),
                    )
                    conn.send({"ok": True, "value": float(val)})
                
                elif cmd == "flux_pa_hardsphere_vec":
                    x1 = np.asarray(msg["x1"], dtype=np.float64)
                    x2 = np.asarray(msg["x2"], dtype=np.float64)

                    if x1.shape != x2.shape:
                        raise ValueError(f"x1 and x2 must have the same shape, got {x1.shape} and {x2.shape}")

                    out = api.gamupc_flux_pa_hardsphere_vec(
                        x1,
                        x2,
                        bool(msg["force_pnohad1"]),
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})
                

                elif cmd == "flux_pa_woodssaxon":
                    val = api.gamupc_flux_pa_woodssaxon(
                        float(msg["x1"]),
                        float(msg["x2"]),
                        bool(msg["force_pnohad1"]),
                    )
                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "flux_pa_woodssaxon_vec":
                    x1 = np.asarray(msg["x1"], dtype=np.float64)
                    x2 = np.asarray(msg["x2"], dtype=np.float64)

                    if x1.shape != x2.shape:
                        raise ValueError(f"x1 and x2 must have the same shape, got {x1.shape} and {x2.shape}")

                    out = api.gamupc_flux_pa_woodssaxon_vec(
                        x1,
                        x2,
                        bool(msg["force_pnohad1"]),
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})
                

                elif cmd == "flux_ab_hardsphere":
                    val = api.gamupc_flux_ab_hardsphere(
                        float(msg["x1"]),
                        float(msg["x2"]),
                        bool(msg["force_pnohad1"]),
                    )
                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "flux_ab_hardsphere_vec":
                    x1 = np.asarray(msg["x1"], dtype=np.float64)
                    x2 = np.asarray(msg["x2"], dtype=np.float64)

                    if x1.shape != x2.shape:
                        raise ValueError(f"x1 and x2 must have the same shape, got {x1.shape} and {x2.shape}")

                    out = api.gamupc_flux_ab_hardsphere_vec(
                        x1,
                        x2,
                        bool(msg["force_pnohad1"]),
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})
                

                elif cmd == "flux_ab_woodssaxon":
                    val = api.gamupc_flux_ab_woodssaxon(
                        float(msg["x1"]),
                        float(msg["x2"]),
                        bool(msg["force_pnohad1"]),
                    )
                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "flux_ab_woodssaxon_vec":
                    x1 = np.asarray(msg["x1"], dtype=np.float64)
                    x2 = np.asarray(msg["x2"], dtype=np.float64)

                    if x1.shape != x2.shape:
                        raise ValueError(f"x1 and x2 must have the same shape, got {x1.shape} and {x2.shape}")

                    out = api.gamupc_flux_ab_woodssaxon_vec(
                        x1,
                        x2,
                        bool(msg["force_pnohad1"]),
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})
                
                elif cmd == "deltab_pp_at_x1x2":
                    val = api.gamupc_deltab_pp_at_x1x2(
                        float(msg["x1"]),
                        float(msg["x2"]),
                        bool(msg["force_pnohad1"]),
                    )
                    conn.send({"ok": True, "value": float(val)})
                
                elif cmd == "deltab_pp_at_x1x2_vec":
                    x1 = np.asarray(msg["x1"], dtype=np.float64)
                    x2 = np.asarray(msg["x2"], dtype=np.float64)

                    if x1.shape != x2.shape:
                        raise ValueError(f"x1 and x2 must have the same shape, got {x1.shape} and {x2.shape}")

                    out = api.gamupc_deltab_pp_at_x1x2_vec(
                        x1,
                        x2,
                        bool(msg["force_pnohad1"]),
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})

                elif cmd == "deltab_pa_at_x1x2":
                    val = api.gamupc_deltab_pa_at_x1x2(
                        float(msg["x1"]),
                        float(msg["x2"]),
                        bool(msg["force_pnohad1"]),
                    )
                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "deltab_pa_at_x1x2_vec":
                    x1 = np.asarray(msg["x1"], dtype=np.float64)
                    x2 = np.asarray(msg["x2"], dtype=np.float64)

                    if x1.shape != x2.shape:
                        raise ValueError(f"x1 and x2 must have the same shape, got {x1.shape} and {x2.shape}")

                    out = api.gamupc_deltab_pa_at_x1x2_vec(
                        x1,
                        x2,
                        bool(msg["force_pnohad1"]),
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})
                
                elif cmd == "deltab_ab_at_x1x2":
                    val = api.gamupc_deltab_ab_at_x1x2(
                        float(msg["x1"]),
                        float(msg["x2"]),
                        bool(msg["force_pnohad1"]),
                    )
                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "deltab_ab_at_x1x2_vec":
                    x1 = np.asarray(msg["x1"], dtype=np.float64)
                    x2 = np.asarray(msg["x2"], dtype=np.float64)

                    if x1.shape != x2.shape:
                        raise ValueError(f"x1 and x2 must have the same shape, got {x1.shape} and {x2.shape}")

                    out = api.gamupc_deltab_ab_at_x1x2_vec(
                        x1,
                        x2,
                        bool(msg["force_pnohad1"]),
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})


                elif cmd == "lgammagamma_upc":
                    val = api.gamupc_lgammagamma_upc(
                        float(msg["scale"]),
                        int(msg["icoll"]),
                        int(msg["iprofile"]),
                    )
                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "lgammagamma_upc_vec":
                    scale = np.asarray(msg["scale"], dtype=np.float64)

                    out = api.gamupc_lgammagamma_upc_vec(
                        scale,
                        int(msg["icoll"]),
                        int(msg["iprofile"]),
                    )
                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})

                elif cmd == "dlgammagammadw_upc":
                    val = api.gamupc_dlgammagammadw_upc(
                        float(msg["scale"]),
                        int(msg["icoll"]),
                        int(msg["iprofile"]),
                    )
                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "dlgammagammadw_upc_vec":
                    scale = np.asarray(msg["scale"], dtype=np.float64)

                    out = api.gamupc_dlgammagammadw_upc_vec(
                        scale,
                        int(msg["icoll"]),
                        int(msg["iprofile"]),
                    )
                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})

                elif cmd == "deltab_at_w":
                    val = api.gamupc_deltab_upc_at_w(
                        float(msg["scale"]),
                        int(msg["icoll"]),
                        int(msg["iprofile"]),
                    )
                    conn.send({"ok": True, "value": float(val)})
                
                elif cmd == "deltab_at_w_vec":
                    scale = np.asarray(msg["scale"], dtype=np.float64)
                    out = api.gamupc_deltab_upc_at_w_vec(
                        scale,
                        int(msg["icoll"]),
                        int(msg["iprofile"]),
                    )
                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})

                elif cmd == "generate_proton_Q2":
                    val = api.gamupc_generate_proton_Q2(
                        float(msg["x"]),float(msg["Q2max"])
                    )
                    conn.send({"ok": True, "value": float(val)})
                
                elif cmd == "generate_proton_Q2_N":
                    val = api.gamupc_generate_proton_Q2_N(
                        int(msg["n"]),float(msg["x"]),float(msg["Q2max"])
                    )
                    conn.send({"ok": True, "value": np.asarray(val, dtype=np.float64)})

                elif cmd == "generate_proton_Q2_vec":
                    x = np.asarray(msg["x"], dtype=np.float64)

                    out = api.gamupc_generate_proton_Q2_vec(
                        x,
                        float(msg["Q2max"]),
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})

                elif cmd == "generate_proton_Q2_N_vec":
                    x = np.asarray(msg["x"], dtype=np.float64)

                    out = api.gamupc_generate_proton_Q2_N_vec(
                        int(msg["n"]),
                        x,
                        float(msg["Q2max"]),
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})

                elif cmd == "generate_ion_Q2":
                    val = api.gamupc_generate_ion_Q2(
                        int(msg["ibeam"]),
                        float(msg["x"]),
                        float(msg["Q2max"]),
                        float(msg["RA"]),
                        float(msg["aA"]),
                        float(msg["wA"])
                    )

                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "generate_ion_Q2_N":
                    val = api.gamupc_generate_ion_Q2_N(
                        int(msg["n"]),
                        int(msg["ibeam"]),
                        float(msg["x"]),
                        float(msg["Q2max"]),
                        float(msg["RA"]),
                        float(msg["aA"]),
                        float(msg["wA"])
                    )

                    conn.send({"ok": True, "value": np.asarray(val, dtype=np.float64)})

                elif cmd == "generate_ion_Q2_vec":
                    x = np.asarray(msg["x"], dtype=np.float64)

                    out = api.gamupc_generate_ion_Q2_vec(
                        int(msg["ibeam"]),
                        x,
                        float(msg["Q2max"]),
                        float(msg["RA"]),
                        float(msg["aA"]),
                        float(msg["wA"])
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})

                elif cmd == "generate_ion_Q2_N_vec":
                    x = np.asarray(msg["x"], dtype=np.float64)

                    out = api.gamupc_generate_ion_Q2_N_vec(
                        int(msg["n"]),
                        int(msg["ibeam"]),
                        x,
                        float(msg["Q2max"]),
                        float(msg["RA"]),
                        float(msg["aA"]),
                        float(msg["wA"])
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})

                elif cmd == "pnd_proton_edff":
                    val = api.gamupc_pnd_proton_edff(
                        float(msg["b"]), 
                        float(msg["Ega"]),
                        float(msg["Ebeam"])
                    )

                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "pnd_proton_edff_vec":
                    b = np.asarray(msg["b"], dtype=np.float64)

                    out = api.gamupc_pnd_proton_edff_vec(
                        b,
                        float(msg["Ega"]),
                        float(msg["Ebeam"])
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})

                elif cmd == "pnd_proton_chff":
                    val = api.gamupc_pnd_proton_chff(
                        float(msg["b"]), 
                        float(msg["Ega"]),
                        float(msg["Ebeam"]),
                        bool(msg["corr"])
                    )

                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "pnd_proton_chff_vec":
                    b = np.asarray(msg["b"], dtype=np.float64)

                    out = api.gamupc_pnd_proton_chff_vec(
                        b,
                        float(msg["Ega"]),
                        float(msg["Ebeam"]),
                        bool(msg["corr"])
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})

                elif cmd == "pnd_ion_chff":
                    val = api.gamupc_pnd_ion_chff(
                        float(msg["b"]),
                        float(msg["Ega"]),
                        float(msg["Ebeam"]),
                        float(msg["RR"]),
                        float(msg["w"]),
                        float(msg["aa"]),
                        int(msg["ibeam"])
                    )

                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "pnd_ion_chff_vec":
                    b = np.asarray(msg["b"], dtype=np.float64)

                    out = api.gamupc_pnd_ion_chff_vec(
                        b,
                        float(msg["Ega"]),
                        float(msg["Ebeam"]),
                        float(msg["RR"]),
                        float(msg["w"]),
                        float(msg["aa"]),
                        int(msg["ibeam"])
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})

                elif cmd == "pflux_proton_EDFF":
                    val = api.gamupc_pflux_proton_EDFF(
                        float(msg["x"]),
                        float(msg["Ebeam"]),)

                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "pflux_proton_EDFF_vec":
                    x = np.asarray(msg["x"], dtype=np.float64)

                    out = api.gamupc_pflux_proton_EDFF_vec(
                        x,
                        float(msg["Ebeam"]),
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})

                elif cmd == "pflux_proton_ChFF":
                    val = api.gamupc_pflux_proton_ChFF(
                        float(msg["x"]),
                        float(msg["Ebeam"]),
                        bool(msg["corr"]),
                    )

                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "pflux_proton_ChFF_vec":
                    x = np.asarray(msg["x"], dtype=np.float64)

                    out = api.gamupc_pflux_proton_ChFF_vec(
                        x,
                        float(msg["Ebeam"]),
                        bool(msg["corr"]),
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})

                elif cmd == "pflux_ion_EDFF":
                    val = api.gamupc_pflux_ion_EDFF(
                        float(msg["x"]),
                        float(msg["Ebeam"]),
                        float(msg["Z"]),
                        float(msg["RA"])
                    )

                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "pflux_ion_EDFF_vec":
                    x = np.asarray(msg["x"], dtype=np.float64)

                    out = api.gamupc_pflux_ion_EDFF_vec(
                        x,
                        float(msg["Ebeam"]),
                        float(msg["Z"]),
                        float(msg["RA"])
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})

                elif cmd == "pflux_ion_ChFF":
                    val = api.gamupc_pflux_ion_ChFF(
                        float(msg["x"]),
                        float(msg["Ebeam"]),
                        float(msg["Z"]),
                        float(msg["RA"]),
                        float(msg["wA"]),
                        float(msg["aA"]),
                        int(msg["ibeam"])
                    )

                    conn.send({"ok": True, "value": float(val)})

                elif cmd == "pflux_ion_ChFF_vec":
                    x = np.asarray(msg["x"], dtype=np.float64)

                    out = api.gamupc_pflux_ion_ChFF_vec(
                        x,
                        float(msg["Ebeam"]),
                        float(msg["Z"]),
                        float(msg["RA"]),
                        float(msg["wA"]),
                        float(msg["aA"]),
                        int(msg["ibeam"])
                    )

                    conn.send({"ok": True, "value": np.asarray(out, dtype=np.float64)})

                else:
                    conn.send(
                        {
                            "ok": False,
                            "error": f"Unknown command: {cmd}",
                            "traceback": "",
                        }
                    )

            except Exception as exc:
                conn.send(
                    {
                        "ok": False,
                        "error": str(exc),
                        "traceback": traceback.format_exc(),
                    }
                )

    finally:
        try:
            conn.close()
        except Exception:
            pass
