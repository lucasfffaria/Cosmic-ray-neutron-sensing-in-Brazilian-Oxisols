GAMA T0_LAT_MEDIO_BR_t000 | transmissao 0.662 MeV, LAT_MEDIO_BR
10 1 -1.19 1 -2 3 -4 5 -6 IMP:P=1 $ placa de solo
11 0 -9 (-1:2:-3:4:-5:6) IMP:P=1 $ vacuo
99 0 9 IMP:P=0 $ fora

1 pz 0
2 pz 10
3 px -50
4 px 50
5 py -50
6 py 50
9 so 120

m1 1000 -1.3893053e-02 3000 -1.0000000e-05 5000 -1.5000000e-05 6000
     -4.9000000e-03 8000 -5.2367472e-01 13000 -1.3895980e-01 14000
     -2.1471364e-01 17000 -3.0000000e-05 22000 -8.9902335e-03 25000
     -3.8723092e-04 26000 -9.4420328e-02 62000 -3.0000000e-06 64000
     -3.0000000e-06
mode p
nps 200000
ctme 6
rand gen=2 seed=19073486328125 stride=152917
prdmp 2j 1 2
sdef pos=0 0 -30 erg=0.662 par=p
fc5 detector pontual no eixo (bin d=2: nao colidido)
f5:p 0 0 40 0
e5 0.331 0.65869 0.66531
c Gerado automaticamente por CRNS_Latossolos (pipeline.py)

