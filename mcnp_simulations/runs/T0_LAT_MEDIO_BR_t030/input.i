GAMA T0_LAT_MEDIO_BR_t030 | transmissao 0.662 MeV, LAT_MEDIO_BR
10 1 -1.49 1 -2 3 -4 5 -6 IMP:P=1 $ placa de solo
11 0 -9 (-1:2:-3:4:-5:6) IMP:P=1 $ vacuo
99 0 9 IMP:P=0 $ fora

1 pz 0
2 pz 10
3 px -50
4 px 50
5 py -50
6 py 50
9 so 120

m1 1000 -3.3627353e-02 3000 -7.9865772e-06 5000 -1.1979866e-05 6000
     -3.9134228e-03 8000 -5.9704758e-01 13000 -1.1098132e-01 14000
     -1.7148271e-01 17000 -2.3959732e-05 22000 -7.1801194e-03 25000
     -3.0926497e-04 26000 -7.5409524e-02 62000 -2.3959732e-06 64000
     -2.3959732e-06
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

