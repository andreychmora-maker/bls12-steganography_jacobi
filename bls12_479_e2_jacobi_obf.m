/*=============================================================================
  bls12_479_e2_jacobi_obf.m
  End-to-End Elligator 2 + Extended Jacobi Quartic (J_{3/4, -3/16})
  Obfuscation (Elligator Squared, N=16) & Deobfuscation on BLS12-479+
=============================================================================*/

clear;

/* 1. BLS12-479+ Domain Parameters */
z_seed := 1208925819614629174710379; // 0x10000000000000000106B
p := 1040582850105330743815570414239668597581975900197275493095847470017583224665441180782578049215009464174278151947833029365685675660572997417552727;
q := 2135987035920910082424725939022606311951813826328944970011055391196968409943322276941101673173241;
fcc_scalar := Abs(1 - z_seed);       // 81-bit (HW = 6)
inv_fcc    := Modinv(fcc_scalar, q);

Fp := FiniteField(p);
E  := EllipticCurve([Fp!0, Fp!1]);

a1       := Fp!3 / Fp!4;
twoa1    := Fp!3 / Fp!2;
d_jq     := -Fp!3 / Fp!16;
exp_sqrt := (p + 1) div 4;

cmov := function(a, b, cond)
    return a + cond * (b - a);
end function;

/* 2. Elligator 2 Forward & Inverse (1 CT Fp exponentiation each) */
E2_Fwd_Affine := function(r)
    r2 := r^2;
    D  := Fp!1 - r2;
    N1 := Fp!3;
    N2 := -Fp!3 * r2;

    D2 := D^2;
    g1 := N1 * D * (N1^2 - 3*N1*D + 3*D2);
    s1 := g1^exp_sqrt;

    // branch = 0 if g1 is square (Branch 1), 1 otherwise (Branch 2)
    branch := (s1^2 eq g1) select 0 else 1;
    b_fp   := Fp!branch;

    N  := cmov(N1, N2, b_fp);
    Y0 := cmov(s1, r * s1, b_fp);

    invD := D^(-1);
    u    := N * invD;
    y    := Y0 * (invD^2);

    // Deterministic sign convention: sgn0(y) == branch
    y_sgn := (Integers()!y) mod 2;
    if y_sgn ne branch then
        y := -y;
    end if;
    return E![u - Fp!1, y];
end function;

E2_Inv_CT := function(Q)
    u := Q[1] + Fp!1;
    y := Q[2];

    w := u * (u - Fp!3);
    t := w^exp_sqrt;
    valid := (t^2 eq w);

    branch := Fp!((Integers()!y) mod 2);
    denom  := cmov(u, u - Fp!3, branch);
    r      := t * (denom^(-1));
    return valid, r;
end function;

/* 3. Extended Jacobi Quartic J_{3/4, -3/16} Weighted Projective Arithmetic */
Weierstrass_To_Jq := function(P)
    u := P[1] + Fp!1;
    y := P[2];
    return [2*u, u*(u^2 - Fp!3), y];
end function;

Jq_To_Weierstrass := function(P)
    X := P[1]; Y := P[2]; Z := P[3];
    X2 := X^2; Z2 := Z^2;
    t   := 4 * (Z2 + Y);
    inv := (2 * X2 * X)^(-1);
    return E![(t + X2) * X * inv, 2 * Z * (t + 3*X2) * inv];
end function;

Jq_Dbl := function(P)
    X1 := P[1]; Y1 := P[2]; Z1 := P[3];
    A := X1^2; B := Z1^2; C := Y1^2; D := B^2;
    F  := C - twoa1 * A * B;
    Z3 := 2*D - F;
    X3 := 2 * X1 * Z1 * Y1;
    Y3 := 2 * C * F - Z3^2;
    return [X3, Y3, Z3];
end function;

Jq_Add := function(P, Q)
    X1 := P[1]; Y1 := P[2]; Z1 := P[3];
    X2 := Q[1]; Y2 := Q[2]; Z2 := Q[3];
    X1s := X1^2; Z1s := Z1^2; X2s := X2^2; Z2s := Z2^2;
    dXX := d_jq * X1s * X2s;
    ZZ  := Z1s * Z2s;
    XZ  := X1 * X2 * Z1 * Z2;
    Z3  := ZZ - dXX;
    X3  := X1 * Y2 * Z1 + X2 * Y1 * Z2;
    Y3  := (Y1 * Y2 + twoa1 * XZ) * (ZZ + dXX)
           + 2 * d_jq * XZ * (X1s * Z2s + X2s * Z1s);
    return [X3, Y3, Z3];
end function;

/* Public-scalar / wNAF-style binary mul for FCC (HW=6) and fast blinding */
Jq_ScalarMul_Bin := function(P, k)
    bits := IntegerToSequence(k, 2);
    R := P;
    for i := #bits - 1 to 1 by -1 do
        R := Jq_Dbl(R);
        if bits[i] eq 1 then
            R := Jq_Add(R, P);
        end if;
    end for;
    return R;
end function;

/* Branchless Constant-Time Montgomery Ladder */
Jq_CSwap := function(P, Q, bit)
    b := Fp!bit;
    tX := b * (P[1] - Q[1]);
    tY := b * (P[2] - Q[2]);
    tZ := b * (P[3] - Q[3]);
    return [P[1] - tX, P[2] - tY, P[3] - tZ],
           [Q[1] + tX, Q[2] + tY, Q[3] + tZ];
end function;

Jq_ScalarMul_CT := function(P, k)
    bits := IntegerToSequence(k, 2);
    R0 := [Fp!0, Fp!1, Fp!1]; // Identity on J_{a1, d}
    R1 := P;
    for i := #bits to 1 by -1 do
        b := bits[i];
        R0, R1 := Jq_CSwap(R0, R1, b);
        R1 := Jq_Add(R0, R1);
        R0 := Jq_Dbl(R0);
        R0, R1 := Jq_CSwap(R0, R1, b);
    end for;
    return R0;
end function;

/*=============================================================================
  1. VERIFICATION SUITE (Elligator 2 round-trip + 20 full live-key round-trips)
=============================================================================*/
print "--- 1. Running E2 Inverse & Full Obfuscation Round-Trip Verification ---";
for i := 1 to 50 do
    repeat r := Random(Fp); until (r ne 0) and (r^2 ne 1);
    Q := E2_Fwd_Affine(r);
    ok, r_rec := E2_Inv_CT(Q);
    assert ok;
    assert (r_rec eq r) or (r_rec eq -r);
    assert E2_Fwd_Affine(r_rec) eq Q;
end for;

for i := 1 to 20 do
    P_raw := Random(E);
    P     := fcc_scalar * P_raw; // Valid G1 key of prime order q
    assert q * P eq E!0;

    // Sender: pre-scale + cofactor blinding [q]R in Jacobi
    P_pre  := inv_fcc * P;
    R_rand := Random(E);
    P_jq   := Jq_Add(Weierstrass_To_Jq(P_pre),
                     Jq_ScalarMul_CT(Weierstrass_To_Jq(R_rand), q));
    P_bld  := Jq_To_Weierstrass(P_jq);

    // Pick-and-Check loop
    found := false;
    repeat
        u := Random(Fp);
        if (u ne 0) and (u^2 ne 1) then
            Pu := E2_Fwd_Affine(u);
            Q  := P_bld - Pu;
            if (Q ne E!0) and (Q[1] ne -Fp!1) and (Q[1] ne Fp!2) then
                found, v := E2_Inv_CT(Q);
            end if;
        end if;
    until found;

    // Receiver: 2x E2_Fwd + Jacobi Add + FCC [|1-z|]
    Q0    := Weierstrass_To_Jq(E2_Fwd_Affine(u));
    Q1    := Weierstrass_To_Jq(E2_Fwd_Affine(v));
    P_rec := Jq_To_Weierstrass(Jq_ScalarMul_Bin(Jq_Add(Q0, Q1), fcc_scalar));
    assert P_rec eq P;
end for;
print ">> ALL 50 E2-INV & 20 FULL LIVE-KEY ROUND-TRIP ASSERTIONS PASSED!\n";

/*=============================================================================
  2. BENCHMARK SUITE (Magma cycles @ 2.7 GHz)
=============================================================================*/
CPU_GHz := 2.7;
to_cyc := function(dt, n)
    return Round((dt / n) * CPU_GHz * 10^9);
end function;

N_map := 5000;
N_mul := 500;

r_pool := [ Random(Fp) : i in [1..N_map] ];
P_test := Random(E);
P_jq   := Weierstrass_To_Jq(P_test);
Q_pool := [ E2_Fwd_Affine(r_pool[i]) : i in [1..N_map] ];

t0 := Cputime();
for i := 1 to N_map do _ := E2_Fwd_Affine(r_pool[i]); end for;
c_fwd := to_cyc(Cputime(t0), N_map);

t0 := Cputime();
for i := 1 to N_map do _, _ := E2_Inv_CT(Q_pool[i]); end for;
c_inv := to_cyc(Cputime(t0), N_map);

t0 := Cputime();
for i := 1 to N_mul do _ := Jq_ScalarMul_Bin(P_jq, q); end for;
c_bld_bin := to_cyc(Cputime(t0), N_mul);

t0 := Cputime();
for i := 1 to N_mul do _ := Jq_ScalarMul_CT(P_jq, q); end for;
c_bld_ct := to_cyc(Cputime(t0), N_mul);

t0 := Cputime();
for i := 1 to N_mul do _ := Jq_ScalarMul_Bin(P_jq, fcc_scalar); end for;
c_fcc_bin := to_cyc(Cputime(t0), N_mul);

t0 := Cputime();
for i := 1 to N_mul do _ := Jq_ScalarMul_CT(P_jq, fcc_scalar); end for;
c_fcc_ct := to_cyc(Cputime(t0), N_mul);

c_deobf_bin := 2 * c_fwd + c_fcc_bin;
c_deobf_ct  := 2 * c_fwd + c_fcc_ct;
c_obf_bin16 := c_bld_bin + 16 * (c_fwd + c_inv);
c_obf_ct16  := c_bld_ct  + 16 * (c_fwd + c_inv);

print "--- 2. BLS12-479+ Elligator 2 + Jacobi Benchmark Results (@ 2.7 GHz) ---";
printf "Forward Map (1 CT exp)          : %o cycles\n", c_fwd;
printf "Inverse Map (1 CT exp)          : %o cycles\n", c_inv;
printf "Blinding [q]R (Bin / CT)        : %o / %o cycles\n", c_bld_bin, c_bld_ct;
printf "FCC |1-z|P    (Bin / CT)        : %o / %o cycles\n", c_fcc_bin, c_fcc_ct;
print "-----------------------------------------------------------------------";
printf "Receiver Deobf. (Bin / HW=6)    : %o cycles\n", c_deobf_bin;
printf "Receiver Deobf. (CT Ladder)     : %o cycles\n", c_deobf_ct;
printf "Sender Obf. (Bin, N=16)         : %o cycles\n", c_obf_bin16;
printf "Sender Obf. (CT,  N=16)         : %o cycles\n", c_obf_ct16;
