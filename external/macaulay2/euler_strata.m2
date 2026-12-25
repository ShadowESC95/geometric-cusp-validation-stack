-- Euler characteristics of the strata of the double cover w^2 = 16 Gbar (GATE_6_PROOF part 15, E6; run 35).
-- Gbar is the homogenised Baikov Gram polynomial G = baikov_gram(s, t) of geocusp.twisted_basis.
-- Method: CharacteristicClasses' Euler (CSM classes), open sets by subtracting the boundary.
-- The package is probabilistic. Over QQ its random choices are small rationals and the first run (run 35)
-- was not reproducible; over ZZ/32749 three seeds gave identical output (run 35b). That assumes 32749 is a
-- prime of good reduction for these schemes.
-- Run: M2 --script external/macaulay2/euler_strata.m2   (about a minute)
-- Expected, at each of the four points: chi(Xbar) 6 chi(X_T) 3 chi(X_Y) 0 chi(X_H) -3;
-- chi(Y) 0 chi(H_Y) 3 chi(Q) -3; chi(Q_t) -7 at the two generic t, -6 at the three nonzero critical values,
-- -3 at t = 0. Controls: 6 and 5.
needsPackage "CharacteristicClasses";
setRandomSeed 1;
eu = I -> Euler(I);
R5 = ZZ/32749[x0,x1,x2,x3,x4,x5];
print("RESULT control quadric P5 " | toString eu ideal(x0^2+x1^2+x2^2+x3^2+x4^2+x5^2));
print("RESULT control P4 " | toString eu ideal(x5));
-- (s,t) = (1,3)
R = ZZ/32749[w,Z0,Z1,Z2,Z3,Z4];
Gb = 9*Z0^2/16 - 9*Z0*Z1/8 - 3*Z0*Z2/8 - 9*Z0*Z3/8 - 3*Z0*Z4/8 + 9*Z1^2/16 + 3*Z1*Z2/8 - 15*Z1*Z3/8 + 3*Z1*Z4/8 + Z2^2/16 + 3*Z2*Z3/8 - 7*Z2*Z4/8 + 9*Z3^2/16 + 3*Z3*Z4/8 + Z4^2/16;
F = w^2 - 16*Gb;
X = eu ideal F; A0 = eu ideal(F, Z0*Z1*Z2*Z3*Z4); A1 = eu ideal(F, Z1*Z2*Z3*Z4);
E0 = eu ideal(F, Z0); E0b = eu ideal(F, Z0, Z1*Z2*Z3*Z4);
print("RESULT A 1,3 chi(Xbar) " | toString X | " chi(X_T) " | toString(X - A0) | " chi(X_Y) " | toString(X - A1) | " chi(X_H) " | toString(E0 - E0b));
S = ZZ/32749[Z0,Z1,Z2,Z3,Z4];
Gb = 9*Z0^2/16 - 9*Z0*Z1/8 - 3*Z0*Z2/8 - 9*Z0*Z3/8 - 3*Z0*Z4/8 + 9*Z1^2/16 + 3*Z1*Z2/8 - 15*Z1*Z3/8 + 3*Z1*Z4/8 + Z2^2/16 + 3*Z2*Z3/8 - 7*Z2*Z4/8 + 9*Z3^2/16 + 3*Z3*Z4/8 + Z4^2/16;
Yb = eu ideal Gb; Yd = eu ideal(Gb, Z1*Z2*Z3*Z4); Qd = eu ideal(Gb, Z0*Z1*Z2*Z3*Z4);
H = eu ideal(Gb, Z0); Hd = eu ideal(Gb, Z0, Z1*Z2*Z3*Z4);
print("RESULT A 1,3 chi(Y) " | toString(Yb - Yd) | " chi(H_Y) " | toString(H - Hd) | " chi(Q) " | toString(Yb - Qd));
Gt = Gb - (7/3)*Z0^2;
print("RESULT A 1,3 t=7/3 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (-5/11)*Z0^2;
print("RESULT A 1,3 t=-5/11 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (3/4)*Z0^2;
print("RESULT A 1,3 t=3/4 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (9/4)*Z0^2;
print("RESULT A 1,3 t=9/4 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (9/16)*Z0^2;
print("RESULT A 1,3 t=9/16 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (0)*Z0^2;
print("RESULT A 1,3 t=0 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
-- (s,t) = (-1,-3)
R = ZZ/32749[w,Z0,Z1,Z2,Z3,Z4];
Gb = 9*Z0^2/16 + 9*Z0*Z1/8 + 3*Z0*Z2/8 + 9*Z0*Z3/8 + 3*Z0*Z4/8 + 9*Z1^2/16 + 3*Z1*Z2/8 - 15*Z1*Z3/8 + 3*Z1*Z4/8 + Z2^2/16 + 3*Z2*Z3/8 - 7*Z2*Z4/8 + 9*Z3^2/16 + 3*Z3*Z4/8 + Z4^2/16;
F = w^2 - 16*Gb;
X = eu ideal F; A0 = eu ideal(F, Z0*Z1*Z2*Z3*Z4); A1 = eu ideal(F, Z1*Z2*Z3*Z4);
E0 = eu ideal(F, Z0); E0b = eu ideal(F, Z0, Z1*Z2*Z3*Z4);
print("RESULT A -1,-3 chi(Xbar) " | toString X | " chi(X_T) " | toString(X - A0) | " chi(X_Y) " | toString(X - A1) | " chi(X_H) " | toString(E0 - E0b));
S = ZZ/32749[Z0,Z1,Z2,Z3,Z4];
Gb = 9*Z0^2/16 + 9*Z0*Z1/8 + 3*Z0*Z2/8 + 9*Z0*Z3/8 + 3*Z0*Z4/8 + 9*Z1^2/16 + 3*Z1*Z2/8 - 15*Z1*Z3/8 + 3*Z1*Z4/8 + Z2^2/16 + 3*Z2*Z3/8 - 7*Z2*Z4/8 + 9*Z3^2/16 + 3*Z3*Z4/8 + Z4^2/16;
Yb = eu ideal Gb; Yd = eu ideal(Gb, Z1*Z2*Z3*Z4); Qd = eu ideal(Gb, Z0*Z1*Z2*Z3*Z4);
H = eu ideal(Gb, Z0); Hd = eu ideal(Gb, Z0, Z1*Z2*Z3*Z4);
print("RESULT A -1,-3 chi(Y) " | toString(Yb - Yd) | " chi(H_Y) " | toString(H - Hd) | " chi(Q) " | toString(Yb - Qd));
Gt = Gb - (7/3)*Z0^2;
print("RESULT A -1,-3 t=7/3 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (-5/11)*Z0^2;
print("RESULT A -1,-3 t=-5/11 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (3/4)*Z0^2;
print("RESULT A -1,-3 t=3/4 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (9/4)*Z0^2;
print("RESULT A -1,-3 t=9/4 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (9/16)*Z0^2;
print("RESULT A -1,-3 t=9/16 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (0)*Z0^2;
print("RESULT A -1,-3 t=0 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
-- (s,t) = (-11/10,-29/10)
R = ZZ/32749[w,Z0,Z1,Z2,Z3,Z4];
Gb = 101761*Z0^2/160000 + 9251*Z0*Z1/8000 + 3509*Z0*Z2/8000 + 9251*Z0*Z3/8000 + 3509*Z0*Z4/8000 + 841*Z1^2/1600 + 319*Z1*Z2/800 - 1479*Z1*Z3/800 + 319*Z1*Z4/800 + 121*Z2^2/1600 + 319*Z2*Z3/800 - 759*Z2*Z4/800 + 841*Z3^2/1600 + 319*Z3*Z4/800 + 121*Z4^2/1600;
F = w^2 - 16*Gb;
X = eu ideal F; A0 = eu ideal(F, Z0*Z1*Z2*Z3*Z4); A1 = eu ideal(F, Z1*Z2*Z3*Z4);
E0 = eu ideal(F, Z0); E0b = eu ideal(F, Z0, Z1*Z2*Z3*Z4);
print("RESULT A -11/10,-29/10 chi(Xbar) " | toString X | " chi(X_T) " | toString(X - A0) | " chi(X_Y) " | toString(X - A1) | " chi(X_H) " | toString(E0 - E0b));
S = ZZ/32749[Z0,Z1,Z2,Z3,Z4];
Gb = 101761*Z0^2/160000 + 9251*Z0*Z1/8000 + 3509*Z0*Z2/8000 + 9251*Z0*Z3/8000 + 3509*Z0*Z4/8000 + 841*Z1^2/1600 + 319*Z1*Z2/800 - 1479*Z1*Z3/800 + 319*Z1*Z4/800 + 121*Z2^2/1600 + 319*Z2*Z3/800 - 759*Z2*Z4/800 + 841*Z3^2/1600 + 319*Z3*Z4/800 + 121*Z4^2/1600;
Yb = eu ideal Gb; Yd = eu ideal(Gb, Z1*Z2*Z3*Z4); Qd = eu ideal(Gb, Z0*Z1*Z2*Z3*Z4);
H = eu ideal(Gb, Z0); Hd = eu ideal(Gb, Z0, Z1*Z2*Z3*Z4);
print("RESULT A -11/10,-29/10 chi(Y) " | toString(Yb - Yd) | " chi(H_Y) " | toString(H - Hd) | " chi(Q) " | toString(Yb - Qd));
Gt = Gb - (7/3)*Z0^2;
print("RESULT A -11/10,-29/10 t=7/3 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (-5/11)*Z0^2;
print("RESULT A -11/10,-29/10 t=-5/11 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (3509/4000)*Z0^2;
print("RESULT A -11/10,-29/10 t=3509/4000 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (9251/4000)*Z0^2;
print("RESULT A -11/10,-29/10 t=9251/4000 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (101761/160000)*Z0^2;
print("RESULT A -11/10,-29/10 t=101761/160000 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (0)*Z0^2;
print("RESULT A -11/10,-29/10 t=0 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
-- (s,t) = (2,5)
R = ZZ/32749[w,Z0,Z1,Z2,Z3,Z4];
Gb = 25*Z0^2/4 - 25*Z0*Z1/4 - 5*Z0*Z2/2 - 25*Z0*Z3/4 - 5*Z0*Z4/2 + 25*Z1^2/16 + 5*Z1*Z2/4 - 45*Z1*Z3/8 + 5*Z1*Z4/4 + Z2^2/4 + 5*Z2*Z3/4 - 3*Z2*Z4 + 25*Z3^2/16 + 5*Z3*Z4/4 + Z4^2/4;
F = w^2 - 16*Gb;
X = eu ideal F; A0 = eu ideal(F, Z0*Z1*Z2*Z3*Z4); A1 = eu ideal(F, Z1*Z2*Z3*Z4);
E0 = eu ideal(F, Z0); E0b = eu ideal(F, Z0, Z1*Z2*Z3*Z4);
print("RESULT A 2,5 chi(Xbar) " | toString X | " chi(X_T) " | toString(X - A0) | " chi(X_Y) " | toString(X - A1) | " chi(X_H) " | toString(E0 - E0b));
S = ZZ/32749[Z0,Z1,Z2,Z3,Z4];
Gb = 25*Z0^2/4 - 25*Z0*Z1/4 - 5*Z0*Z2/2 - 25*Z0*Z3/4 - 5*Z0*Z4/2 + 25*Z1^2/16 + 5*Z1*Z2/4 - 45*Z1*Z3/8 + 5*Z1*Z4/4 + Z2^2/4 + 5*Z2*Z3/4 - 3*Z2*Z4 + 25*Z3^2/16 + 5*Z3*Z4/4 + Z4^2/4;
Yb = eu ideal Gb; Yd = eu ideal(Gb, Z1*Z2*Z3*Z4); Qd = eu ideal(Gb, Z0*Z1*Z2*Z3*Z4);
H = eu ideal(Gb, Z0); Hd = eu ideal(Gb, Z0, Z1*Z2*Z3*Z4);
print("RESULT A 2,5 chi(Y) " | toString(Yb - Yd) | " chi(H_Y) " | toString(H - Hd) | " chi(Q) " | toString(Yb - Qd));
Gt = Gb - (7/3)*Z0^2;
print("RESULT A 2,5 t=7/3 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (-5/11)*Z0^2;
print("RESULT A 2,5 t=-5/11 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (35/4)*Z0^2;
print("RESULT A 2,5 t=35/4 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (175/8)*Z0^2;
print("RESULT A 2,5 t=175/8 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (25/4)*Z0^2;
print("RESULT A 2,5 t=25/4 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
Gt = Gb - (0)*Z0^2;
print("RESULT A 2,5 t=0 chi(Q_t) " | toString(eu ideal Gt - eu ideal(Gt, Z0*Z1*Z2*Z3*Z4)));
exit 0
