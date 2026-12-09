DETECTOR C1_E2.073e-04 | BF3 E=0.0002073 MeV
c Detector no vacuo, dentro da esfera-fonte
10 1 -0.001839594 -1 3 -4 IMP:N=1 $ gas
11 2 -2.699 -2 5 -6 (1:-3:4) IMP:N=1 $ parede Al
12 3 -0.95 -7 (2:-5:6) IMP:N=1 $ HDPE
14 0 -9 7 IMP:N=1 $ vacuo
99 0 9 IMP:N=0 $ fora

c Tubo (eixo y), parede de Al, moderador HDPE, esfera-fonte
1 cy 2.54
2 cy 2.62
3 py -15
4 py 15
5 py -15.08
6 py 15.08
7 rpp -5.12 5.12 -17.58 17.58 -5.12 5.12
9 so 24.01276

c gas BF3 0.66 atm
m1  5010.00c  2.4000000e-01  5011.00c  1.0000000e-02
     9019.00c  7.5000000e-01
c aluminio
m2  13027.00c  1.0000000e+00
c polietileno de alta densidade
m3  1001.00c  6.6659000e-01  1002.00c  7.6666667e-05
     6012.00c  3.2976667e-01  6013.00c  3.5666667e-03
mt3 poly.20t
c absorvedor puro (so para o FM)
m5  5010.00c  1.0000000e+00
mode n
nps 8166022
ctme 7
rand gen=2 seed=19073486328125 stride=152917
prdmp 2j 1 2
c Campo isotropico: fonte na esfera 9, cosseno para dentro
sdef sur=9 nrm=-1 dir=d1 erg=0.0002073 par=n
si1 0 1
sp1 -21 1
fc4 absorcoes no gas por cm3 (N_abs x sigma_a)
f4:n 10
sd4 608.049
fm4 1.586202e-05 5 -2
fc14 fluxo no gas
f14:n 10
sd14 608.049
c Gerado automaticamente por CRNS_Latossolos (pipeline.py)

