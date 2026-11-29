/*
===========================================================================
Corrected Standalone Verification & Benchmark Suite for BLS12-479+ and
BLS12-539+ Extended Jacobi Quartic Pipelines (Homogeneous P^2 Model)

Fixes applied:
  1. Exact d = 3, a_2 = -3 Extended Jacobi Quartic formulas:
       Y^2 * Z^2 = 3*X^4 - 3*X^2*Z^2 + Z^4
     in both DedicatedAddJq_Prj (8M + 5S + 2C) and UnifiedAddJq_Prj.
  2. Real curve points on E_target: y^2 = x^3 + 1 and
     E_isog: y^2 = x^3 - 15*x + 22 with full end-to-end assertion tests.
  3. Exact curve scalars: optimal cofactor blinding q (321b / 361b) and
     exact FCC scalar |z - 1| (81b / 91b).
  4. Eliminated redundant inversions in obfuscation (using Z_2 = 1 on
     P_base) and deobfuscation (single batch inversion for w = 2 table;
     zero inversions inside Montgomery ladder).
===========================================================================
*/

SetSeed(20261129);

/* ========================================================================
   1. Homogeneous P^2 Extended Jacobi Quartic Arithmetic Library (Hisil)
      Curve: Y^2 * Z^2 = d * X^4 + a_2 * X^2 * Z^2 + Z^4
   ======================================================================== */

// Dedicated Doubling: 3M + 4S + 1C + 3add (independent of d)
DedicatedDblJq_Prj := function(a_2_val, PrjPoint)
    X_1 := PrjPoint[1]; Y_1 := PrjPoint[2]; Z_1 := PrjPoint[3];
    A := 2 * Z_1^2;
    B := X_1^2;
    C := Y_1^2;
    E := 2 * X_1 * Y_1;
    F := a_2_val * B;
    G := C - F;
    H := A - G;
    Z_3 := H^2;
    return [E * H, 2 * C * G - Z_3, Z_3];
end function;

// Unified Addition (arbitrary d, a_2): 9M + 7S + 3C + 15add
UnifiedAddJq_Prj := function(d_val, a_2_val, PrjPoint1, PrjPoint2)
    X_1 := PrjPoint1[1]; Y_1 := PrjPoint1[2]; Z_1 := PrjPoint1[3];
    X_2 := PrjPoint2[1]; Y_2 := PrjPoint2[2]; Z_2 := PrjPoint2[3];
    A := Z_1 * Z_2;
    B := Y_1 * Y_2;
    C := X_1 * X_2;
    D := (X_1 + Y_1) * (X_2 + Y_2) - B - C;
    F := (X_1 * Z_2)^2;
    G := (Z_1 * X_2)^2;
    H := A^2;
    J := C^2;
    K := d_val * J;
    L := H - K;
    M := L^2;
    N := (A + L)^2 - H - M;
    P := (A + C)^2 - H - J;
    return [D * N, 2 * A * (B + a_2_val * C) * (H + K) + 2 * d_val * P * (F + G), 2 * M];
end function;

// Accelerated Dedicated Mixed Addition (arbitrary d, a_2; requires Z_2 = 1):
// 8M + 5S + 2C + 10add
DedicatedAddJq_Prj := function(d_val, a_2_val, PrjPoint1, PrjPoint2)
    X_1 := PrjPoint1[1]; Y_1 := PrjPoint1[2]; Z_1 := PrjPoint1[3];
    X_2 := PrjPoint2[1]; Y_2 := PrjPoint2[2];
    A := Z_1;
    B := Y_1 * Y_2;
    C := X_1 * X_2;
    D := (X_1 - Y_1) * (X_2 + Y_2) - C + B;
    F := X_1^2;
    G := (Z_1 * X_2)^2;
    return [D * (F - G), (B - a_2_val * C) * (F + G) - 2 * C * (A^2 + d_val * C^2), A * D^2];
end function;

// Montgomery Batch Inversion
BatchInvert := function(elements)
    n := #elements;
    if n eq 0 then return []; end if;
    if n eq 1 then return [elements[1]^-1]; end if;
    Fp_loc := Parent(elements[1]);
    prods := [Fp_loc!1 : i in [1..n]];
    prods[1] := elements[1];
    for i in [2..n] do
        prods[i] := prods[i-1] * elements[i];
    end for;

    inv := prods[n]^-1;
    invs := [Fp_loc!1 : i in [1..n]];
    for i in [n .. 2 by -1] do
        invs[i] := prods[i-1] * inv;
        inv := inv * elements[i];
    end for;
    invs[1] := inv;
    return invs;
end function;

// Signed Windowed NAF (odd digits in {-(2^w - 1), ..., +(2^w - 1)})
NAF_w := procedure(~ArrayNAF, Scalar, w)
    Rise2_w   := 2^w;
    Rise2_wP1 := 2^(w + 1);
    Tmp := Scalar;
    while Tmp gt 0 do
        if IsOdd(Tmp) then
            Val := Tmp mod Rise2_wP1;
            if Val ge Rise2_w then
                Val -:= Rise2_wP1;
            end if;
            Tmp -:= Val;
        else
            Val := 0;
        end if;
        Append(~ArrayNAF, Val);
        Tmp div:= 2;
    end while;
end procedure;

// Normalized Precomputation Table (handles arbitrary projective Z != 0)
CreateLookUpTable_wNAF := function(d_val, a_2_val, w, PrjPoint)
    Fp_loc := Parent(PrjPoint[1]);
    ZeroPt := [Fp_loc!0, Fp_loc!1, Fp_loc!1];
    Rise2_w := 2^w;
    Table := [ZeroPt : i in [1..Rise2_w]];

    P2 := DedicatedDblJq_Prj(a_2_val, PrjPoint);

    // Special single-inversion fast path for w = 2 (table needs only P and 3P)
    if w eq 2 then
        P3 := UnifiedAddJq_Prj(d_val, a_2_val, PrjPoint, P2);
        if PrjPoint[3] eq Fp_loc!1 then
            Table[1] := PrjPoint;
            zinv3 := P3[3]^-1;
            Table[3] := [P3[1] * zinv3, P3[2] * zinv3, Fp_loc!1];
        else
            invs := BatchInvert([PrjPoint[3], P3[3]]);
            Table[1] := [PrjPoint[1] * invs[1], PrjPoint[2] * invs[1], Fp_loc!1];
            Table[3] := [P3[1] * invs[2], P3[2] * invs[2], Fp_loc!1];
        end if;
        return Table;
    end if;

    // General w >= 3 path: normalize P (if needed) + P2 in 1 inversion,
    // then normalize all remaining odd multiples in 1 batch inversion
    if PrjPoint[3] eq Fp_loc!1 then
        Table[1] := PrjPoint;
        Zinv2 := P2[3]^-1;
        P2_norm := [P2[1] * Zinv2, P2[2] * Zinv2, Fp_loc!1];
    else
        invs12 := BatchInvert([PrjPoint[3], P2[3]]);
        Table[1] := [PrjPoint[1] * invs12[1], PrjPoint[2] * invs12[1], Fp_loc!1];
        P2_norm  := [P2[1] * invs12[2], P2[2] * invs12[2], Fp_loc!1];
    end if;

    proj_Z := [];
    idx_map := [];
    for i in [3 .. Rise2_w - 1 by 2] do
        P_next := DedicatedAddJq_Prj(d_val, a_2_val, Table[i-2], P2_norm);
        Table[i] := P_next;
        Append(~proj_Z, P_next[3]);
        Append(~idx_map, i);
    end for;

    if #proj_Z gt 0 then
        Z_invs := BatchInvert(proj_Z);
        for k in [1..#idx_map] do
            i := idx_map[k];
            Table[i] := [Table[i][1] * Z_invs[k], Table[i][2] * Z_invs[k], Fp_loc!1];
        end for;
    end if;

    return Table;
end function;

// High-Throughput Mode: wNAF Scalar Multiplication
ScalarMulJqwNAF_Prj := function(d_val, a_2_val, w, Scalar, PrjPoint)
    Fp_loc := Parent(PrjPoint[1]);
    if Scalar eq 0 then return [Fp_loc!0, Fp_loc!1, Fp_loc!1]; end if;

    ArrayNAF := [];
    NAF_w(~ArrayNAF, Scalar, w);
    Table := CreateLookUpTable_wNAF(d_val, a_2_val, w, PrjPoint);

    ResultPoint := [Fp_loc!0, Fp_loc!1, Fp_loc!1];
    started := false;

    for i := #ArrayNAF to 1 by -1 do
        if started then
            ResultPoint := DedicatedDblJq_Prj(a_2_val, ResultPoint);
        end if;

        Val := ArrayNAF[i];
        if Val ne 0 then
            P_add := Val gt 0 select Table[Val] else [-Table[-Val][1], Table[-Val][2], Table[-Val][3]];
            if not started then
                ResultPoint := P_add;
                started := true;
            else
                ResultPoint := DedicatedAddJq_Prj(d_val, a_2_val, ResultPoint, P_add);
            end if;
        end if;
    end for;
    return ResultPoint;
end function;

// SPA-Resistant Constant-Time Mode: Branchless Montgomery Ladder
// Strict per-bit cost: 1 UnifiedAdd + 1 DedicatedDbl + 2 arithmetic cswaps (0 inversions)
ScalarMulJqMontgomery_Prj := function(d_val, a_2_val, Scalar, nbits, PrjPoint)
    Fp_loc := Parent(PrjPoint[1]);
    R0 := [Fp_loc!0, Fp_loc!1, Fp_loc!1];
    R1 := PrjPoint;

    bits := Intseq(Scalar, 2);
    while #bits lt nbits do
        Append(~bits, 0);
    end while;

    for i := nbits to 1 by -1 do
        m := Fp_loc!bits[i]; // 0 or 1 in Fp (branchless mask)

        // Constant-time conditional swap (pre-step)
        dX := m * (R0[1] - R1[1]); R0[1] -:= dX; R1[1] +:= dX;
        dY := m * (R0[2] - R1[2]); R0[2] -:= dY; R1[2] +:= dY;
        dZ := m * (R0[3] - R1[3]); R0[3] -:= dZ; R1[3] +:= dZ;

        R1 := UnifiedAddJq_Prj(d_val, a_2_val, R0, R1);
        R0 := DedicatedDblJq_Prj(a_2_val, R0);

        // Constant-time conditional swap (post-step)
        dX := m * (R0[1] - R1[1]); R0[1] -:= dX; R1[1] +:= dX;
        dY := m * (R0[2] - R1[2]); R0[2] -:= dY; R1[2] +:= dY;
        dZ := m * (R0[3] - R1[3]); R0[3] -:= dZ; R1[3] +:= dZ;
    end for;
    return R0;
end function;

/* ========================================================================
   2. End-to-End Verification & Core Benchmark Runner
   ======================================================================== */

VerifyAndBenchmark := procedure(label, p_val, iterations, run_full_width_bench)
    Fp := FiniteField(p_val);

    // Dynamically recover BLS12 seed z, subgroup order q, cofactor h, FCC scalar |z-1|
    z_approx := Iroot(3 * p_val, 6);
    z_val := 0;
    for cand in [-z_approx-2 .. -z_approx+2] cat [z_approx-2 .. z_approx+2] do
        if (cand - 1)^2 * (cand^4 - cand^2 + 1) div 3 + cand eq p_val then
            z_val := cand;
            break;
        end if;
    end for;
    assert z_val ne 0;

    q            := z_val^4 - z_val^2 + 1;
    Cofactor     := (z_val - 1)^2 div 3;
    FastCofactor := Abs(z_val - 1);
    InvScalar    := Integers()!((Integers(q)!(2 * FastCofactor))^-1);

    p_bits   := #Intseq(p_val, 2);
    q_bits   := #Intseq(q, 2);
    fcc_bits := #Intseq(FastCofactor, 2);

    // Shared BLS12-479+ / BLS12-539+ curves and Jacobi Quartic constants
    E_target := EllipticCurve([Fp | 0, 1]);
    E_isog   := EllipticCurve([Fp | -15, 22]);
    Identity := E_target!0;

    theta := Fp!2;
    b_bj  := Fp!-3;   // 3*theta^2 + A_isog = -3
    a_2   := Fp!-3;   // 2*a_1 = -3
    d_jq  := Fp!3;    // (a_bj^2 - 4*b_bj)/16 = 3

    // Birational maps (Homogeneous P^2: x_J = X_J/Z_J, y_J = Y_J/Z_J)
    W2J := function(P)
        if P eq E_isog!0 then return [Fp!0, Fp!1, Fp!1]; end if;
        x := P[1]; y := P[2];
        if y eq 0 and x eq theta then return [Fp!0, Fp!-1, Fp!1]; end if;
        xs := x - theta;
        return [2 * xs * y, xs * (xs^2 - b_bj), y^2];
    end function;

    J2W := function(PJ)
        XJ := PJ[1]; YJ := PJ[2]; ZJ := PJ[3];
        if ZJ eq 0 then return E_isog!0; end if;
        if XJ eq 0 and YJ eq ZJ then return E_isog!0; end if;
        if XJ eq 0 and YJ eq -ZJ then return E_isog![theta, 0]; end if;
        num_u := 2*ZJ^2 + 2*YJ*ZJ - XJ^2;
        den_u := XJ^2;
        num_v := 2*ZJ * (2*ZJ^2 + 2*YJ*ZJ - 3*XJ^2);
        den_v := XJ^3;
        return E_isog![num_u / den_u, num_v / den_v];
    end function;

    // Explicit 2-Isogeny bridges
    Isogeny2Target := function(P_isog)
        if P_isog eq E_isog!0 then return Identity; end if;
        x := P_isog[1]; y := P_isog[2];
        x_den := x - 2;
        if x_den eq 0 then return Identity; end if;
        X_i := x - 3 / x_den;
        Y_i := y + 3 * y / (x_den^2);
        return E_target![X_i / 4, Y_i / 8];
    end function;

    EvaluateBackwardMap := function(P_target)
        if P_target eq Identity then return E_isog!0; end if;
        x := P_target[1]; y := P_target[2];
        if x eq -1 then return E_isog!0; end if;
        return E_isog![x + 3 / (x + 1), y * (x^2 + 2*x - 2) / ((x + 1)^2)];
    end function;

    printf "======================================================================\n";
    printf "%o: p = %o-bit | q = %o-bit | |z-1| = %o-bit | d = 3, a_2 = -3\n",
           label, p_bits, q_bits, fcc_bits;
    printf "======================================================================\n";

    /* --- A. End-to-End Algebraic Correctness Check (Both Modes) --- */
    G_target := Cofactor * Random(E_target);
    while G_target eq Identity do G_target := Cofactor * Random(E_target); end while;
    SK := Random(1, q - 1);
    PK := SK * G_target;

    P_scaled    := InvScalar * PK;
    P_isog_base := EvaluateBackwardMap(P_scaled);
    P_base_J_raw := W2J(P_isog_base);
    zinv_b := P_base_J_raw[3]^-1;
    P_base_norm := [P_base_J_raw[1]*zinv_b, P_base_J_raw[2]*zinv_b, Fp!1];

    R_rand   := Random(E_isog);
    R_rand_J := W2J(R_rand);
    P_u_W    := Random(E_isog);

    // 1) Verify High-Throughput Mode (wNAF: w=5 blinding, w=2 clearing)
    R_cof_wnaf  := ScalarMulJqwNAF_Prj(d_jq, a_2, 5, q, R_rand_J);
    P_isog_wnaf := J2W(DedicatedAddJq_Prj(d_jq, a_2, R_cof_wnaf, P_base_norm));
    P_v_wnaf    := P_isog_wnaf - P_u_W;
    P_sum_wnaf  := UnifiedAddJq_Prj(d_jq, a_2, W2J(P_u_W), W2J(P_v_wnaf));
    P_clr_wnaf  := ScalarMulJqwNAF_Prj(d_jq, a_2, 2, FastCofactor, P_sum_wnaf);
    PK_rec_wnaf := Isogeny2Target(J2W(P_clr_wnaf));
    assert PK_rec_wnaf eq PK;

    // 2) Verify SPA-Resistant Constant-Time Mode (Montgomery Ladder)
    R_cof_ml  := ScalarMulJqMontgomery_Prj(d_jq, a_2, q, q_bits, R_rand_J);
    P_isog_ml := J2W(UnifiedAddJq_Prj(d_jq, a_2, P_base_norm, R_cof_ml));
    P_v_ml    := P_isog_ml - P_u_W;
    P_sum_ml  := UnifiedAddJq_Prj(d_jq, a_2, W2J(P_u_W), W2J(P_v_ml));
    P_clr_ml  := ScalarMulJqMontgomery_Prj(d_jq, a_2, FastCofactor, fcc_bits, P_sum_ml);
    PK_rec_ml := Isogeny2Target(J2W(P_clr_ml));
    assert PK_rec_ml eq PK;

    printf "[PASS] End-to-end 2-isogeny + Jacobi verification (wNAF & Montgomery Ladder)\n";

    /* --- B. Core Algebraic Benchmarks on Real Curve Points --- */
    // Normalize R_rand_J, P_u_J, P_v_J once outside timed loop
    P_u_J := W2J(P_u_W);
    P_v_J := W2J(P_v_wnaf);
    invs_init := BatchInvert([R_rand_J[3], P_u_J[3], P_v_J[3]]);
    R_base_norm := [R_rand_J[1]*invs_init[1], R_rand_J[2]*invs_init[1], Fp!1];
    P_u_norm    := [P_u_J[1]*invs_init[2],    P_u_J[2]*invs_init[2],    Fp!1];
    P_v_norm    := [P_v_J[1]*invs_init[3],    P_v_J[2]*invs_init[3],    Fp!1];

    // B1. High-Throughput Mode (Asymmetric wNAF: w_obf=5, w_deobf=2)
    //     Exact cryptographic scalars: q (blinding) & |z - 1| (FCC)
    ObfCls := 0; DeobfCls := 0;
    for i in [1..iterations] do
        t := ClockCycles();
        R_cof_J  := ScalarMulJqwNAF_Prj(d_jq, a_2, 5, q, R_base_norm);
        P_isog_J := DedicatedAddJq_Prj(d_jq, a_2, R_cof_J, P_base_norm); // Z_2 = 1 -> 0 inversions!
        ObfCls +:= (ClockCycles() - t);

        t := ClockCycles();
        P_sum_J     := DedicatedAddJq_Prj(d_jq, a_2, P_u_norm, P_v_norm); // Z_2 = 1
        P_cleared_J := ScalarMulJqwNAF_Prj(d_jq, a_2, 2, FastCofactor, P_sum_J); // 1 batch inv inside w=2 table
        DeobfCls +:= (ClockCycles() - t);
    end for;
    printf "High-Throughput wNAF (q=%ob, |z-1|=%ob, %o iters):\n", q_bits, fcc_bits, iterations;
    printf "  Obfuscation:   %10o cycles | Deobfuscation: %10o cycles\n",
           ObfCls div iterations, DeobfCls div iterations;

    // B2. SPA-Resistant Constant-Time Mode (Montgomery Ladder)
    //     Exact cryptographic scalars: q (blinding) & |z - 1| (FCC)
    ObfCls := 0; DeobfCls := 0;
    for i in [1..iterations] do
        t := ClockCycles();
        R_cof_J  := ScalarMulJqMontgomery_Prj(d_jq, a_2, q, q_bits, R_base_norm);
        P_isog_J := UnifiedAddJq_Prj(d_jq, a_2, P_base_norm, R_cof_J);
        ObfCls +:= (ClockCycles() - t);

        t := ClockCycles();
        P_sum_J     := UnifiedAddJq_Prj(d_jq, a_2, P_u_norm, P_v_norm);
        P_cleared_J := ScalarMulJqMontgomery_Prj(d_jq, a_2, FastCofactor, fcc_bits, P_sum_J);
        DeobfCls +:= (ClockCycles() - t);
    end for;
    printf "Constant-Time Montgomery Ladder (q=%ob, |z-1|=%ob, %o iters):\n", q_bits, fcc_bits, iterations;
    printf "  Obfuscation:   %10o cycles | Deobfuscation: %10o cycles\n",
           ObfCls div iterations, DeobfCls div iterations;

    // B3. Optional: Full field-width scalar comparison (p-bit blinding vs |z-1|)
    if run_full_width_bench then
        FullScalar := Random(2^(p_bits - 1), 2^p_bits - 1);
        ObfCls := 0;
        for i in [1..iterations] do
            t := ClockCycles();
            R_cof_J  := ScalarMulJqwNAF_Prj(d_jq, a_2, 5, FullScalar, R_base_norm);
            P_isog_J := DedicatedAddJq_Prj(d_jq, a_2, R_cof_J, P_base_norm);
            ObfCls +:= (ClockCycles() - t);
        end for;
        ObfML := 0;
        for i in [1..iterations] do
            t := ClockCycles();
            R_cof_J  := ScalarMulJqMontgomery_Prj(d_jq, a_2, FullScalar, p_bits, R_base_norm);
            P_isog_J := UnifiedAddJq_Prj(d_jq, a_2, P_base_norm, R_cof_J);
            ObfML +:= (ClockCycles() - t);
        end for;
        printf "Full Field-Width (%o-bit) Blinding Reference:\n", p_bits;
        printf "  wNAF Obf:      %10o cycles | Mont. Ladder Obf: %10o cycles\n",
               ObfCls div iterations, ObfML div iterations;
    end if;
    printf "\n";
end procedure;

/* ========================================================================
   3. Execute Verification & Benchmarks
   ======================================================================== */

// Set to 100000 for publication-grade averaging; 1000 for quick local check
ITERATIONS := 1000;
RUN_FULL_WIDTH := true;

p_479 := 1040582850105330743815570414239668597581975900197275493095847470017583224665441180782578049215009464174278151947833029365685675660572997417552727;
p_539 := 1199710345211519035416219429741786876319311421933497483626991418658478319088544596915796254702839442454587420641007826572438113715342206999017869775578752368205297;

VerifyAndBenchmark("BLS12-479+", p_479, ITERATIONS, RUN_FULL_WIDTH);
VerifyAndBenchmark("BLS12-539+", p_539, ITERATIONS, RUN_FULL_WIDTH);
quit;
