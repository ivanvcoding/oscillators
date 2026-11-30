import math
import cmath
import sympy as sp




Rc = 6_250
Zin ,R , Z, s, C, Ce2 = sp.symbols('Zin R Z s C Ce2')


#Used to calculate the input impedance of transistor
def inputimpedence(Re, C, f, B, Vt, Ic):
    

    re = Vt/ Ic 
    Re = Re * (B + 1)
    C = C * (B + 1)
    Rpi = B * re

    real = Rpi + Re 
    imaginary = 1 / (math.i * 2 * math.pi * f * C)

    return real + imaginary

# Finds parallel resistance between two impedances
def parallel(Z,R):

    return (Z * R) / (Z + R)

# Calculates impedance of Phase shift network; Returns in terms of s
def RC_Ladder(r, R4, c, stages):
    
    Zc = 1/ (s * c)
    Z_load = R4 + Zc
    
    for i in range(stages-1):

        Z_load = Zc + parallel(R, Z_load)
        
    return Z_load

#Calculates TF of the phase shift network; Returns in terms of s
def RC_TF(R4, R, C , Stages):

    Zc = 1/(s * C)
    load = R4
    TF = 1
    
    for i in range(Stages):

        base = load + Zc

        TF *=  load / base

        load = parallel(R,base)

    return sp.factor(TF)
        

Zps = sp.cancel(RC_Ladder(R, R, C, 4))
Z_out = parallel(Zps, Rc)

Av =-1 * Z_out / (32 + (1 /( s * Ce2)))

Ajw = Av.subs({
    
    s: sp.I * 2 * math.pi * 1_500,
    Ce2: 100e-6,
    C: 15e-9,
    R: 4_500
    })

print(Ajw)
print(sp.N(sp.Abs(Ajw)))
print(sp.N(sp.arg(Ajw) * 180 / sp.pi))
#####################################
Hs = RC_TF(4500, 4500, 15e-9, 4)
print(Hs)
Hjw = Hs.subs({
    
    s: sp.I * 2 * math.pi * 1500
    }
    )

print(sp.N(sp.Abs(Hjw)))
print(sp.N(sp.arg(Hjw) * 180 / sp.pi))

######################################

Zps = Zps.subs({
    s: sp.I * 2 * math.pi * 1500,
    C: 15e-9,
    R: 4_500
    })
print(sp.N(sp.Abs(Zps)))
print(sp.N(sp.arg(Zps) * 180 / sp.pi))


##print(sp.latex(equation))
##print(sp.latex(Zps))
##print(sp.latex(Z_out))
