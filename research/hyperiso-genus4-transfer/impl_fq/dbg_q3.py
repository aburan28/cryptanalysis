import json, numpy as np
src = open("verify_kernel.py").read()
exec(src[src.index("def block(M):"):src.index("# check psi_g")])
exec(src[src.index("def gamma_of(word):"):src.index("# ---------- symplectic reduction")])
np.set_printoptions(linewidth=200, precision=0, suppress=True)
J = np.block([[np.zeros((4, 4), dtype=np.int64), np.eye(4, dtype=np.int64)], [-np.eye(4, dtype=np.int64), np.zeros((4, 4), dtype=np.int64)]])
for w in ("T_22 T_02 Dshear12", "T_11 T_22 T_33 T_03", "S", "Dshear12"):
    G = gamma_of(w.split(" ")); A, B = G[:4, :4], G[:4, 4:]
    print(w, "| gamma_w symplectic:", np.array_equal(G.T @ J @ G, J), "| B^T A - A^T B mod 4:\n", (B.T @ A - A.T @ B) % 4)
    print("   gamma_w =\n", G)
