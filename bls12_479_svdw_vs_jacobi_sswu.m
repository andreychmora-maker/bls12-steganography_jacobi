/*======================================================================
  End-to-End Same-Curve Comparison on BLS12-479+ (~160-bit security):
    Pipeline A (Non-Isogeny):
      Direct 3-Branch SvDW (RFC 9380 Sec. 6.6.1, Z = 1)
      + Renes-Costello-Batina Complete Weierstrass Arithmetic (a = 0)
    vs.
    Pipeline B (2-Isogeny + Homogeneous P^2 Jacobi Quartic + SSWU):
      Fused 2-Isogeny + Billet-Joye (0 intermediate inversions)
      + P^2 Extended Jacobi Quartic (d = 3, a_2 = -3)
      + SSWU (RFC 9380 Sec. 6.6.2, Z = -9, sqrt(-Z) = 3)

  Both pipelines run strictly as interpreted Magma code with branchless
  constant-time Fp exponentiations for all roots, Legendre checks, and
  divisions in the mapping layers.
======================================================================*/

// Tuning:
//   Online Magma Calculator (~30-60s): ITERS_MAP := 400; ITERS_SCAL := 200;
//   Local MacBook Pro (~2-4 min):      ITERS_MAP := 16000; ITERS_SCAL := 2000;
ITERS_MAP  := 400;   // Mapping benchmark iterations (multiple of N_WRAP)
ITERS_SCAL := 200;   // Full scalar-mul (blinding / FCC) iterations
N_WRAP     := 16;    // Fixed CT Pick-and-Check iterations per obfuscated point

/*======================================================================
  1. BLS12-479+ Domain Parameters & Curve Constants
======================================================================*/
z_seed := 1208925819614629174710379; // 0x10000000000000000106B (HW = 7)
q_ord  := z_seed^4 - z_seed^2 + 1;   // 321-bit prime subgroup order
h_cof  := (z_seed - 1)^2 div 3;      // 159-bit strictly even cofactor
p      := h_cof * q_ord + z_seed;    // 479-bit prime (p = 3 mod 4, p = 1 mod 3)
fcc_k  := Abs(1 - z_seed);           // 81-bit exact FCC scalar

Fp := FiniteField(p);
e_m3_4 := (p - 3) div 4;
e_p1_4 := (p + 1) div 4;
e_leg  := (p - 1) div 2;
e_inv  := p - 2;
inv2   := Fp!2^-1;

// Target curve E: y^2 = x^3 + 1 (A = 0, B = 1, b3 = 3)
B_E := Fp!1;

// 2-Isogenous curve E_isog: y^2 = x^3 - 15x + 22 (j = 54000)
A_is := Fp!(-15);
B_is := Fp!22;

// Direct SvDW constants on E: y^2 = x^3 + 1 (RFC 9380 Sec. 6.6.1, Z = 1)
Z_svdw  := Fp!1;
c1_sw   := Z_svdw^3 + B_E;                      // 2
c2_sw   := -Z_svdw * inv2;                      // -1/2
c3_sw   := (-3 * Z_svdw^2 * c1_sw)^e_p1_4;      // sqrt(-6)
assert c3_sw^2 eq -3 * Z_svdw^2 * c1_sw;
c4_sw   := -4 * c1_sw * (3 * Z_svdw^2)^-1;      // -8/3
inv_2c1 := (2 * c1_sw)^-1;                      // 1/4

// Strictly RFC-9380-compliant SSWU parameter on E_isog: Z = -9
// (non-square, g(B/(ZA)) is square, x^3 - 15x + 31 irreducible, sqrt(-Z) = 3)
Z_sswu     := Fp!(-9);
sqrt_neg_Z := Fp!3;
assert sqrt_neg_Z^2 eq -Z_sswu;

/*======================================================================
  2. Strict Constant-Time Field Helpers & Batch Inversion
======================================================================*/
function CTSelect(a, b, cond)
    return a + cond * (b - a);
end function;

function CTSelect3(P, Q, cond)
    return [ P[1] + cond * (Q[1] - P[1]),
             P[2] + cond * (Q[2] - P[2]),
             P[3] + cond * (Q[3] - P[3]) ];
end function;

// Constant-time sqrt(u/v) for p = 3 mod 4: 1 exponentiation, 0 inversions
function SqrtRatio3Mod4(u, v)
    tv1 := v^2;
    tv2 := u * v;
    tv3 := tv1 * tv2;
    y   := (tv3^e_m3_4) * tv2;
    is_qr := (v * y^2 eq u) select Fp!1 else Fp!0;
    return is_qr, y;
end function;

// Montgomery Batch Inversion for lookup table normalization (1 inversion)
function BatchInv(zs)
    n := #zs;
    if n eq 1 then return [ zs[1]^-1 ]; end if;
    pref := [ zs[1] ];
    for i in [2..n] do Append(~pref, pref[i - 1] * zs[i]); end for;
    inv_all := pref[n]^-1;
    res := [ Fp!0 : i in [1..n] ];
    for i := n to 2 by -1 do
        res[i] := inv_all * pref[i - 1];
        inv_all *:= zs[i];
    end for;
    res[1] := inv_all;
    return res;
end function;

function ComputeWNAF(k, w)
    naf := [];
    kk := k;
    two_w := 2^w;
    half_w := 2^(w - 1);
    while kk gt 0 do
        if IsOdd(kk) then
            d := kk mod two_w;
            if d ge half_w then d -:= two_w; end if;
            kk -:= d;
            Append(~naf, d);
        else
            Append(~naf, 0);
        end if;
        kk div:= 2;
    end while;
    return naf;
end function;

/*======================================================================
  3. PIPELINE A: Direct 3-Branch SvDW + RCB Complete Weierstrass (a = 0)
======================================================================*/

// Forward SvDW on E: y^2 = x^3 + 1 (Strict CT: 4 exponentiations)
function SvDW_Fwd_CT(u)
    tv1  := c1_sw * u^2;
    tv2  := 1 + tv1;
    tv1m := 1 - tv1;
    tv3  := (tv1m * tv2)^e_inv;          // Exp #1 (CT inversion)
    tv4  := u * tv1m * tv3 * c3_sw;
    x1   := c2_sw - tv4;
    x2   := c2_sw + tv4;
    t_sq := tv2^2 * tv3;
    x3   := Z_svdw + c4_sw * t_sq^2;

    g1 := x1^3 + B_E;
    g2 := x2^3 + B_E;
    g3 := x3^3 + B_E;

    y1  := g1^e_p1_4;                    // Exp #2
    ok1 := (y1^2 eq g1) select Fp!1 else Fp!0;
    y2  := g2^e_p1_4;                    // Exp #3
    ok2 := (y2^2 eq g2) select Fp!1 else Fp!0;
    y3  := g3^e_p1_4;                    // Exp #4

    x := CTSelect(CTSelect(x3, x2, ok2), x1, ok1);
    y := CTSelect(CTSelect(y3, y2, ok2), y1, ok1);
    return x, y;
end function;

// Full 3-Branch CT SvDW Inverse on E (Strict CT: 6 exponentiations)
function SvDW_Inv_CT(x)
    // Branch 1
    dx     := x - c2_sw;
    D1     := c3_sw^2 - 4 * c1_sw * dx^2;
    sqD1   := D1^e_p1_4;                 // Exp #1
    ok1    := (sqD1^2 eq D1) select Fp!1 else Fp!0;
    inv_dx := dx^e_inv;                  // Exp #2
    u1     := (-c3_sw + sqD1) * inv_2c1 * inv_dx;

    // Branch 2 (with mandatory forward Legendre validation)
    x1_b2  := -Z_svdw - x;
    leg_b2 := (x1_b2^3 + B_E)^e_leg;     // Exp #3
    ok2    := ok1 * ((leg_b2 eq Fp!(-1)) select Fp!1 else Fp!0);
    u2     := -u1;

    // Branch 3 (with mandatory projective forward Legendre validation)
    ok3a, w  := SqrtRatio3Mod4(x - Z_svdw, c4_sw);            // Exp #4
    ok3b, u3 := SqrtRatio3Mod4(w - 1, c1_sw * (w + 1));       // Exp #5
    D_b3     := 1 + c1_sw * u3^2;
    N_b3     := c2_sw * D_b3 - c3_sw * u3;
    leg_b3   := ((N_b3^3 + B_E * D_b3^3) * D_b3)^e_leg;       // Exp #6
    ok3      := ok3a * ok3b * ((leg_b3 eq Fp!(-1)) select Fp!1 else Fp!0);

    u_out := CTSelect(CTSelect(CTSelect(Fp!0, u3, ok3), u2, ok2), u1, ok1);
    found := ((ok1 + ok2 + ok3) ne Fp!0) select Fp!1 else Fp!0;
    return found, u_out;
end function;

// Renes-Costello-Batina (2016) Complete Weierstrass Arithmetic (a = 0, b3 = 3)
function AddW_Complete(P, Q)
    X1 := P[1]; Y1 := P[2]; Z1 := P[3];
    X2 := Q[1]; Y2 := Q[2]; Z2 := Q[3];
    t0 := X1 * X2; t1 := Y1 * Y2; t2 := Z1 * Z2;
    t3 := (X1 + Y1) * (X2 + Y2) - t0 - t1;
    t4 := (Y1 + Z1) * (Y2 + Z2) - t1 - t2;
    Y3 := (X1 + Z1) * (X2 + Z2) - t0 - t2;
    X3 := 3 * t0;
    t2 := 3 * t2;
    Z3 := t1 + t2; t1 := t1 - t2;
    Y3 := 3 * Y3;
    return [ t3 * t1 - t4 * Y3, t1 * Z3 + Y3 * X3, Z3 * t4 + X3 * t3 ];
end function;

function mAddW_Complete(P, Q) // Z2 = 1
    X1 := P[1]; Y1 := P[2]; Z1 := P[3];
    X2 := Q[1]; Y2 := Q[2];
    t0 := X1 * X2; t1 := Y1 * Y2;
    t3 := (X1 + Y1) * (X2 + Y2) - t0 - t1;
    t4 := Y2 * Z1 + Y1;
    Y3 := X2 * Z1 + X1;
    X3 := 3 * t0;
    t2 := 3 * Z1;
    Z3 := t1 + t2; t1 := t1 - t2;
    Y3 := 3 * Y3;
    return [ t3 * t1 - t4 * Y3, t1 * Z3 + Y3 * X3, Z3 * t4 + X3 * t3 ];
end function;

function DblW_Complete(P) // 6M + 2S + 1C + 9add
    X := P[1]; Y := P[2]; Z := P[3];
    t0 := Y^2;
    Z3 := 8 * t0;
    t1 := Y * Z;
    t2 := 3 * Z^2;
    X3 := t2 * Z3;
    Y3 := t0 + t2;
    Z3 := t1 * Z3;
    t2 := 3 * t2;
    t0 := t0 - t2;
    Y3 := t0 * Y3 + X3;
    X3 := 2 * t0 * X * Y;
    return [ X3, Y3, Z3 ];
end function;

function NegW(P) return [ P[1], -P[2], P[3] ]; end function;

function W_wNAF_Mul(naf, P, w)
    tbl_sz := (w eq 2) select 1 else 2^(w - 2);
    tbl := [ P ];
    if tbl_sz gt 1 then
        P2 := DblW_Complete(P);
        for i in [2..tbl_sz] do Append(~tbl, AddW_Complete(tbl[i - 1], P2)); end for;
    end if;
    invs := BatchInv([ pt[3] : pt in tbl ]);
    ntbl := [ [ tbl[i][1] * invs[i], tbl[i][2] * invs[i], Fp!1 ] : i in [1..tbl_sz] ];
    n := #naf;
    R := ntbl[(naf[n] + 1) div 2];
    for i := n - 1 to 1 by -1 do
        R := DblW_Complete(R);
        d := naf[i];
        if d gt 0 then
            R := mAddW_Complete(R, ntbl[(d + 1) div 2]);
        elif d lt 0 then
            R := mAddW_Complete(R, NegW(ntbl[(-d + 1) div 2]));
        end if;
    end for;
    return R;
end function;

function W_Ladder_CT(bits, P)
    R0 := [ Fp!0, Fp!1, Fp!0 ];
    R1 := P;
    for i := #bits to 1 by -1 do
        b := Fp!bits[i];
        S0 := CTSelect3(R0, R1, b);
        S1 := CTSelect3(R1, R0, b);
        T1 := AddW_Complete(S0, S1);
        T0 := DblW_Complete(S0);
        R0 := CTSelect3(T0, T1, b);
        R1 := CTSelect3(T1, T0, b);
    end for;
    return R0;
end function;

/*======================================================================
  4. PIPELINE B: Fused 2-Isogeny + Homogeneous P^2 Jacobi + SSWU
======================================================================*/

// Forward SSWU on E_isog (Wahby-Boneh Projective CT: 1 exp, 0 invs)
function SSWU_Fwd_Proj_CT(u)
    tv1 := Z_sswu * u^2;
    tv2 := tv1^2 + tv1;
    xn1 := -B_is * (tv2 + 1);
    xd  := A_is * tv2;
    xd2 := xd^2;
    xd3 := xd2 * xd;
    gx1 := xn1^3 + A_is * xn1 * xd2 + B_is * xd3;

    is_qr, y1 := SqrtRatio3Mod4(gx1, xd3);                   // Exp #1
    y2  := Z_sswu * u^3 * sqrt_neg_Z * y1;
    xn2 := tv1 * xn1;

    xn := CTSelect(xn2, xn1, is_qr);
    y  := CTSelect(y2,  y1,  is_qr);
    return xn, y, xd;
end function;

// SSWU CT Inverse: Full 2-Root (3 exps, 0 invs, 0 Legendre checks)
function SSWU_Inv_Full_CT(x)
    okD, sqD := SqrtRatio3Mod4(A_is * x - 3 * B_is, A_is * x + B_is); // Exp #1
    t1 := (-1 + sqD) * inv2;
    t2 := (-1 - sqD) * inv2;
    ok1, u1 := SqrtRatio3Mod4(t1, Z_sswu);                            // Exp #2
    ok2, u2 := SqrtRatio3Mod4(t2, Z_sswu);                            // Exp #3
    u_out := CTSelect(u2, u1, ok1);
    found := okD * (((ok1 + ok2) ne Fp!0) select Fp!1 else Fp!0);
    return found, u_out;
end function;

// SSWU CT Inverse: Single-Root Trial (2 exps, 0 invs, 0 Legendre checks)
function SSWU_Inv_Single_CT(x, rand_bit)
    okD, sqD := SqrtRatio3Mod4(A_is * x - 3 * B_is, A_is * x + B_is); // Exp #1
    t1 := (-1 + sqD) * inv2;
    t2 := (-1 - sqD) * inv2;
    t_sel := CTSelect(t1, t2, rand_bit);
    ok_u, u_out := SqrtRatio3Mod4(t_sel, Z_sswu);                     // Exp #2
    return okD * ok_u, u_out;
end function;

// Homogeneous P^2 Jacobi Quartic (Y^2 Z^2 = 3 X^4 - 3 X^2 Z^2 + Z^4; d=3, a2=-3)
function DedicatedDblJq_Prj(P) // 3M + 4S + 1C + 3add
    X1 := P[1]; Y1 := P[2]; Z1 := P[3];
    A := X1^2; B := Y1^2; C := Z1^2;
    E := -3 * A;
    D := 2 * C + E - B;
    X3 := 2 * X1 * Y1 * D;
    Z3 := D^2;
    Y3 := 2 * B * (B - E) - Z3;
    return [ X3, Y3, Z3 ];
end function;

function UnifiedAddJq_Prj(P, Q) // d = 3, a2 = -3
    X1 := P[1]; Y1 := P[2]; Z1 := P[3];
    X2 := Q[1]; Y2 := Q[2]; Z2 := Q[3];
    A := X1 * X2; B := Y1 * Y2; C := Z1 * Z2;
    D := A^2; E := C^2; F := 3 * D;
    G := E - F; H := E + F;
    T1 := (X1 + Y1) * (X2 + Y2) - A - B;
    X3 := T1 * C * G;
    Z3 := G^2;
    T2 := (X1^2 + Z1^2) * (X2^2 + Z2^2) - D - E;
    dA := 3 * A;
    Y3 := C * (H * (B - dA) + 2 * dA * T2);
    return [ X3, Y3, Z3 ];
end function;

function DedicatedAddJq_Prj(P, Q) // Z2 = 1, d = 3, a2 = -3
    X1 := P[1]; Y1 := P[2]; Z1 := P[3];
    X2 := Q[1]; Y2 := Q[2];
    A := X1 * X2; B := Y1 * Y2;
    D := A^2; E := Z1^2; F := 3 * D;
    G := E - F; H := E + F;
    T1 := (X1 + Y1) * (X2 + Y2) - A - B;
    X3 := T1 * Z1 * G;
    Z3 := G^2;
    T2 := X1^2 + X2^2 * E;
    dA := 3 * A;
    Y3 := Z1 * (H * (B - dA) + 2 * dA * T2);
    return [ X3, Y3, Z3 ];
end function;

function NegJq(P) return [ -P[1], P[2], P[3] ]; end function;

// Fused Sender Lift: E (y^2 = x^3 + 1) -> P^2 Jacobi (0 inversions!)
function Fused_E_to_JQ(x, y)
    dx  := x + 1;
    nx  := x^2 - x + 1;
    ny  := x^2 + 2 * x - 2;
    yny := y * ny;
    return [ 2 * nx * dx * yny, nx * (nx^2 + 3 * dx^2) * dx, yny^2 ];
end function;

// Inversion-Free Lifting of Projective SSWU Point (xn/xd, y) on E_isog -> P^2 Jacobi
// (x_W - 2 = (xn - 2*xd)/xd -> clear denominators: 0 inversions!)
function ProjSSWU_to_JQ(xn, yW, xd)
    dx  := xn - 2 * xd;
    xd2 := xd^2;
    yxd := yW * xd;
    return [ 2 * dx * yxd * xd, dx * (dx^2 + 3 * xd2), yxd^2 * xd ];
end function;

// Single-Inversion Projection: P^2 Jacobi -> Affine E_isog (for Sender Pick-and-Check)
function JQ_to_Eisog(P)
    XJ := P[1]; YJ := P[2]; ZJ := P[3];
    X2 := XJ^2; Z2 := ZJ^2;
    U  := 2 * Z2 - 3 * X2 + 2 * YJ * ZJ;
    inv_X3 := (X2 * XJ)^-1;
    return (U + 2 * X2) * XJ * inv_X3, 2 * ZJ * U * inv_X3;
end function;

// Fused Receiver Return Bridge: P^2 Jacobi -> Affine E (1 shared inversion!)
function Fused_JQ_to_E(P)
    XJ := P[1]; YJ := P[2]; ZJ := P[3];
    X2 := XJ^2; Z2 := ZJ^2;
    U  := 2 * Z2 - 3 * X2 + 2 * YJ * ZJ;
    U2 := U^2; X4 := X2^2;
    inv_den := (4 * X2 * XJ * U)^-1;
    return XJ * (U2 + 2 * X2 * U - 3 * X4) * inv_den,
           ZJ * (U2 + 3 * X4) * inv_den;
end function;

function JQ_wNAF_Mul(naf, P, w)
    tbl_sz := (w eq 2) select 1 else 2^(w - 2);
    tbl := [ P ];
    if tbl_sz gt 1 then
        P2 := DedicatedDblJq_Prj(P);
        for i in [2..tbl_sz] do Append(~tbl, UnifiedAddJq_Prj(tbl[i - 1], P2)); end for;
    end if;
    invs := BatchInv([ pt[3] : pt in tbl ]);
    ntbl := [ [ tbl[i][1] * invs[i], tbl[i][2] * invs[i], Fp!1 ] : i in [1..tbl_sz] ];
    n := #naf;
    R := ntbl[(naf[n] + 1) div 2];
    for i := n - 1 to 1 by -1 do
        R := DedicatedDblJq_Prj(R);
        d := naf[i];
        if d gt 0 then
            R := DedicatedAddJq_Prj(R, ntbl[(d + 1) div 2]);
        elif d lt 0 then
            R := DedicatedAddJq_Prj(R, NegJq(ntbl[(-d + 1) div 2]));
        end if;
    end for;
    return R;
end function;

function JQ_Ladder_CT(bits, P)
    R0 := [ Fp!0, Fp!1, Fp!1 ];
    R1 := P;
    for i := #bits to 1 by -1 do
        b := Fp!bits[i];
        S0 := CTSelect3(R0, R1, b);
        S1 := CTSelect3(R1, R0, b);
        T1 := UnifiedAddJq_Prj(S0, S1);
        T0 := DedicatedDblJq_Prj(S0);
        R0 := CTSelect3(T0, T1, b);
        R1 := CTSelect3(T1, T0, b);
    end for;
    return R0;
end function;

/*======================================================================
  5. END-TO-END VERIFICATION OF BOTH COMPLETE PIPELINES ON BLS12-479+
======================================================================*/
print "======================================================================";
print "  BLS12-479+ (479b, ~160-bit): Non-Isogeny SvDW vs. 2-Isog+Jacobi+SSWU";
print "======================================================================";

// Precompute recodings for exact scalars q (321b) and |1-z| (81b)
naf_q    := ComputeWNAF(q_ord, 5);
naf_fcc  := ComputeWNAF(fcc_k, 2);
bits_q   := Intseq(q_ord, 2);
bits_fcc := Intseq(fcc_k, 2);

// Construct a genuine prime-order G1 public key PK = [h]P_gen on E: y^2 = x^3 + 1
yt_gen := (Fp!28)^e_p1_4;
assert yt_gen^2 eq Fp!28;
P_genW := [ Fp!3, yt_gen, Fp!1 ];
PK_W   := W_Ladder_CT(Intseq(h_cof, 2), P_genW);
invZ   := PK_W[3]^-1;
PK_aff := [ PK_W[1] * invZ, PK_W[2] * invZ, Fp!1 ];
assert PK_aff[2]^2 eq PK_aff[1]^3 + 1;

// 5a. Verify 20/20 live-point round-trips for SvDW (Z=1) and SSWU (Z=-9) + Proj Lift
for k in [2..21] do
    u_t := Fp!k;
    x_sw, y_sw := SvDW_Fwd_CT(u_t);
    assert y_sw^2 eq x_sw^3 + 1;
    f_sw, u_sw := SvDW_Inv_CT(x_sw);
    assert f_sw eq Fp!1;
    x_sw2, _ := SvDW_Fwd_CT(u_sw);
    assert x_sw2 eq x_sw;

    xn, y_ss, xd := SSWU_Fwd_Proj_CT(u_t);
    x_ss := xn * xd^-1;
    assert y_ss^2 eq x_ss^3 + A_is * x_ss + B_is;
    P_lifted := ProjSSWU_to_JQ(xn, y_ss, xd);
    assert P_lifted[2]^2 * P_lifted[3]^2 eq
           3 * P_lifted[1]^4 - 3 * P_lifted[1]^2 * P_lifted[3]^2 + P_lifted[3]^4;
    f_ss, u_ss := SSWU_Inv_Full_CT(x_ss);
    assert f_ss eq Fp!1;
    xn_a, _, xd_a := SSWU_Fwd_Proj_CT(u_ss);
    xn_b, _, xd_b := SSWU_Fwd_Proj_CT((Z_sswu * u_ss)^-1);
    assert (xn_a * xd_a^-1 eq x_ss) or (xn_b * xd_b^-1 eq x_ss);
end for;

// 5b. Verify Full End-to-End Obfuscation -> Deobfuscation for BOTH Pipelines
// Pipeline A (Non-Isogeny Weierstrass): pre-scale by |1-z|^-1 mod q
s_A := Modinv(fcc_k, q_ord);
PK_pre_A := W_Ladder_CT(Intseq(s_A, 2), PK_aff);
R_cof_A  := W_wNAF_Mul(naf_q, P_genW, 5);
P_bld_A  := AddW_Complete(PK_pre_A, R_cof_A);
P_clr_A1 := W_wNAF_Mul(naf_fcc, P_bld_A, 2);
P_clr_A2 := W_Ladder_CT(bits_fcc, P_bld_A);
assert P_clr_A1[1] * P_clr_A1[3]^-1 eq PK_aff[1] and P_clr_A1[2] * P_clr_A1[3]^-1 eq PK_aff[2];
assert P_clr_A2[1] * P_clr_A2[3]^-1 eq PK_aff[1] and P_clr_A2[2] * P_clr_A2[3]^-1 eq PK_aff[2];

// Pipeline B (Fused 2-Isogeny + P^2 Jacobi): pre-scale by (2*|1-z|)^-1 mod q
s_B := Modinv((2 * fcc_k) mod q_ord, q_ord);
PK_pre_B := W_Ladder_CT(Intseq(s_B, 2), PK_aff);
invZ_B   := PK_pre_B[3]^-1;
PK_jq    := Fused_E_to_JQ(PK_pre_B[1] * invZ_B, PK_pre_B[2] * invZ_B);
R_jq     := Fused_E_to_JQ(P_genW[1], P_genW[2]);
R_cof_B1 := JQ_wNAF_Mul(naf_q, R_jq, 5);
R_cof_B2 := JQ_Ladder_CT(bits_q, R_jq);
P_bld_B1 := UnifiedAddJq_Prj(PK_jq, R_cof_B1);
P_bld_B2 := UnifiedAddJq_Prj(PK_jq, R_cof_B2);
xW1, yW1 := JQ_to_Eisog(P_bld_B1);
xW2, yW2 := JQ_to_Eisog(P_bld_B2);
assert xW1 eq xW2 and yW1 eq yW2;
P_rec_B  := ProjSSWU_to_JQ(xW1, yW1, Fp!1);
xE1, yE1 := Fused_JQ_to_E(JQ_wNAF_Mul(naf_fcc, P_rec_B, 2));
xE2, yE2 := Fused_JQ_to_E(JQ_Ladder_CT(bits_fcc, P_rec_B));
assert xE1 eq PK_aff[1] and yE1 eq PK_aff[2];
assert xE2 eq PK_aff[1] and yE2 eq PK_aff[2];

print "[PASS] Full end-to-end verification (SvDW, SSWU, 2-Isog+Jacobi, wNAF & Ladder)\n";

/*======================================================================
  6. BENCHMARKS: COMPONENT COSTS & FULL END-TO-END PIPELINE TOTALS
======================================================================*/
us_r  := [ Random(Fp) : i in [1..ITERS_MAP] ];
xs_r  := [ Random(Fp) : i in [1..ITERS_MAP] ];
b_r   := [ Fp!(i mod 2) : i in [1..ITERS_MAP] ];
for i in [1..ITERS_MAP] do if us_r[i] eq 0 then us_r[i] := Fp!3; end if; end for;
acc := Fp!0;

// --- 6.1 Mapping Layer Benchmarks (BLS12-479+, 479-bit prime) ---
c0 := ClockCycles();
for i in [1..ITERS_MAP] do xf, yf := SvDW_Fwd_CT(us_r[i]); acc +:= xf + yf; end for;
cyc_svdw_fwd := (ClockCycles() - c0) div ITERS_MAP;

c0 := ClockCycles();
for i in [1..ITERS_MAP] do f, uo := SvDW_Inv_CT(xs_r[i]); acc +:= uo + f; end for;
cyc_svdw_inv := (ClockCycles() - c0) div ITERS_MAP;

c0 := ClockCycles();
for i in [1..ITERS_MAP] do xn, yf, xd := SSWU_Fwd_Proj_CT(us_r[i]); acc +:= xn + yf + xd; end for;
cyc_sswu_fwd := (ClockCycles() - c0) div ITERS_MAP;

c0 := ClockCycles();
for i in [1..ITERS_MAP] do f, uo := SSWU_Inv_Full_CT(xs_r[i]); acc +:= uo + f; end for;
cyc_sswu_inv_f := (ClockCycles() - c0) div ITERS_MAP;

c0 := ClockCycles();
for i in [1..ITERS_MAP] do f, uo := SSWU_Inv_Single_CT(xs_r[i], b_r[i]); acc +:= uo + f; end for;
cyc_sswu_inv_s := (ClockCycles() - c0) div ITERS_MAP;

// --- 6.2 Cofactor Blinding (321-bit q) & FCC (81-bit |1-z|) Benchmarks ---
// Pipeline A (Weierstrass RCB Complete): wNAF & CT Ladder
c0 := ClockCycles();
for i in [1..ITERS_SCAL] do
    R := AddW_Complete(W_wNAF_Mul(naf_q, P_genW, 5), PK_pre_A);
    invZ := R[3]^-1; acc +:= R[1] * invZ;
end for;
cyc_W_bld_wnaf := (ClockCycles() - c0) div ITERS_SCAL;

c0 := ClockCycles();
for i in [1..ITERS_SCAL] do
    R := AddW_Complete(W_Ladder_CT(bits_q, P_genW), PK_pre_A);
    invZ := R[3]^-1; acc +:= R[1] * invZ;
end for;
cyc_W_bld_lad := (ClockCycles() - c0) div ITERS_SCAL;

Pu_W := [ Fp!3, yt_gen, Fp!1 ]; Pv_W := PK_aff;
c0 := ClockCycles();
for i in [1..ITERS_SCAL] do
    R := W_wNAF_Mul(naf_fcc, AddW_Complete(Pu_W, Pv_W), 2);
    invZ := R[3]^-1; acc +:= R[1] * invZ;
end for;
cyc_W_fcc_wnaf := (ClockCycles() - c0) div ITERS_SCAL;

c0 := ClockCycles();
for i in [1..ITERS_SCAL] do
    R := W_Ladder_CT(bits_fcc, AddW_Complete(Pu_W, Pv_W));
    invZ := R[3]^-1; acc +:= R[1] * invZ;
end for;
cyc_W_fcc_lad := (ClockCycles() - c0) div ITERS_SCAL;

// Pipeline B (Fused 2-Isogeny + P^2 Jacobi): wNAF & CT Ladder
xn1, y1s, xd1 := SSWU_Fwd_Proj_CT(Fp!5);
xn2, y2s, xd2 := SSWU_Fwd_Proj_CT(Fp!7);

c0 := ClockCycles();
for i in [1..ITERS_SCAL] do
    P_l := Fused_E_to_JQ(PK_aff[1], PK_aff[2]);
    R_b := UnifiedAddJq_Prj(JQ_wNAF_Mul(naf_q, R_jq, 5), P_l);
    xW, yW := JQ_to_Eisog(R_b); acc +:= xW + yW;
end for;
cyc_J_bld_wnaf := (ClockCycles() - c0) div ITERS_SCAL;

c0 := ClockCycles();
for i in [1..ITERS_SCAL] do
    P_l := Fused_E_to_JQ(PK_aff[1], PK_aff[2]);
    R_b := UnifiedAddJq_Prj(JQ_Ladder_CT(bits_q, R_jq), P_l);
    xW, yW := JQ_to_Eisog(R_b); acc +:= xW + yW;
end for;
cyc_J_bld_lad := (ClockCycles() - c0) div ITERS_SCAL;

c0 := ClockCycles();
for i in [1..ITERS_SCAL] do
    Pu_J := ProjSSWU_to_JQ(xn1, y1s, xd1);
    Pv_J := ProjSSWU_to_JQ(xn2, y2s, xd2);
    xE, yE := Fused_JQ_to_E(JQ_wNAF_Mul(naf_fcc, UnifiedAddJq_Prj(Pu_J, Pv_J), 2));
    acc +:= xE + yE;
end for;
cyc_J_fcc_wnaf := (ClockCycles() - c0) div ITERS_SCAL;

c0 := ClockCycles();
for i in [1..ITERS_SCAL] do
    Pu_J := ProjSSWU_to_JQ(xn1, y1s, xd1);
    Pv_J := ProjSSWU_to_JQ(xn2, y2s, xd2);
    xE, yE := Fused_JQ_to_E(JQ_Ladder_CT(bits_fcc, UnifiedAddJq_Prj(Pu_J, Pv_J)));
    acc +:= xE + yE;
end for;
cyc_J_fcc_lad := (ClockCycles() - c0) div ITERS_SCAL;

/*======================================================================
  7. FULL END-TO-END SUMMARY REPORT (RECEIVER & SENDER)
======================================================================*/
print "--- 1. MAPPING LAYER (479-bit Fp, Strict CT, per call) ---";
printf "Direct SvDW Fwd (4 exps) : %9o cyc | SSWU Fwd (1 exp)      : %9o cyc (%ox faster)\n",
       cyc_svdw_fwd, cyc_sswu_fwd, RealField(4)!(cyc_svdw_fwd / cyc_sswu_fwd);
printf "Direct SvDW Inv (6 exps) : %9o cyc | SSWU Inv Full (3 exps): %9o cyc (%ox faster)\n",
       cyc_svdw_inv, cyc_sswu_inv_f, RealField(4)!(cyc_svdw_inv / cyc_sswu_inv_f);
printf "                         : %9o cyc | SSWU Inv Sng  (2 exps): %9o cyc (%ox faster)\n\n",
       cyc_svdw_inv, cyc_sswu_inv_s, RealField(4)!(cyc_svdw_inv / cyc_sswu_inv_s);

print "--- 2. COFACTOR ARITHMETIC CORE (321b Blinding / 81b FCC, Interpreted) ---";
printf "wNAF Blinding  | Weierstrass RCB : %9o cyc | Fused Jacobi : %9o cyc (%ox faster)\n",
       cyc_W_bld_wnaf, cyc_J_bld_wnaf, RealField(4)!(cyc_W_bld_wnaf / cyc_J_bld_wnaf);
printf "wNAF FCC       | Weierstrass RCB : %9o cyc | Fused Jacobi : %9o cyc (%ox faster)\n",
       cyc_W_fcc_wnaf, cyc_J_fcc_wnaf, RealField(4)!(cyc_W_fcc_wnaf / cyc_J_fcc_wnaf);
printf "CT Ladder Bld  | Weierstrass RCB : %9o cyc | Fused Jacobi : %9o cyc (%ox faster)\n",
       cyc_W_bld_lad, cyc_J_bld_lad, RealField(4)!(cyc_W_bld_lad / cyc_J_bld_lad);
printf "CT Ladder FCC  | Weierstrass RCB : %9o cyc | Fused Jacobi : %9o cyc (%ox faster)\n\n",
       cyc_W_fcc_lad, cyc_J_fcc_lad, RealField(4)!(cyc_W_fcc_lad / cyc_J_fcc_lad);

// Full End-to-End Receiver (Deobfuscation): 2 Fwd Maps + Point Sum + FCC + Final Map
rec_A_wnaf := 2 * cyc_svdw_fwd + cyc_W_fcc_wnaf;
rec_B_wnaf := 2 * cyc_sswu_fwd + cyc_J_fcc_wnaf;
rec_A_lad  := 2 * cyc_svdw_fwd + cyc_W_fcc_lad;
rec_B_lad  := 2 * cyc_sswu_fwd + cyc_J_fcc_lad;

// Full End-to-End Sender (Obfuscation): Blinding + N=16 CT Pick-and-Check (On-the-Fly)
snd_A_wnaf   := cyc_W_bld_wnaf + N_WRAP * (cyc_svdw_fwd + cyc_svdw_inv);
snd_B_wnaf_f := cyc_J_bld_wnaf + N_WRAP * (cyc_sswu_fwd + cyc_sswu_inv_f);
snd_B_wnaf_s := cyc_J_bld_wnaf + N_WRAP * (cyc_sswu_fwd + cyc_sswu_inv_s);

snd_A_lad    := cyc_W_bld_lad  + N_WRAP * (cyc_svdw_fwd + cyc_svdw_inv);
snd_B_lad_f  := cyc_J_bld_lad  + N_WRAP * (cyc_sswu_fwd + cyc_sswu_inv_f);
snd_B_lad_s  := cyc_J_bld_lad  + N_WRAP * (cyc_sswu_fwd + cyc_sswu_inv_s);

print "======================================================================";
printf "REC (wNAF)  | SvDW+W: %10o | Isog+JQ+SSWU: %10o (%ox)\n",
       rec_A_wnaf, rec_B_wnaf, RealField(4)!(rec_A_wnaf / rec_B_wnaf);
printf "REC (CT)    | SvDW+W: %10o | Isog+JQ+SSWU: %10o (%ox)\n",
       rec_A_lad, rec_B_lad, RealField(4)!(rec_A_lad / rec_B_lad);
printf "SND wNAF F  | SvDW+W: %10o | Isog+JQ+SSWU: %10o (%ox)\n",
       snd_A_wnaf, snd_B_wnaf_f, RealField(4)!(snd_A_wnaf / snd_B_wnaf_f);
printf "SND wNAF S  | SvDW+W: %10o | Isog+JQ+SSWU: %10o (%ox)\n",
       snd_A_wnaf, snd_B_wnaf_s, RealField(4)!(snd_A_wnaf / snd_B_wnaf_s);
printf "SND CT   F  | SvDW+W: %10o | Isog+JQ+SSWU: %10o (%ox)\n",
       snd_A_lad, snd_B_lad_f, RealField(4)!(snd_A_lad / snd_B_lad_f);
printf "SND CT   S  | SvDW+W: %10o | Isog+JQ+SSWU: %10o (%ox)\n",
       snd_A_lad, snd_B_lad_s, RealField(4)!(snd_A_lad / snd_B_lad_s);
print "======================================================================";
assert acc eq acc;
quit;
