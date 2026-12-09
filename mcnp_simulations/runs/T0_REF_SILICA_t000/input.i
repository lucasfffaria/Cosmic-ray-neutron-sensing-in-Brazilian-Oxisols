GAMA T0_REF_SILICA_t000 | transmissao 0.662 MeV, REF_SILICA
10 1 -1.4 1 -2 3 -4 5 -6 IMP:P=1 $ placa de solo
11 0 -9 (-1:2:-3:4:-5:6) IMP:P=1 $ vacuo
99 0 9 IMP:P=0 $ fora

1 pz 0
2 pz 10
3 px -50
4 px 50
5 py -50
6 py 50
9 so 120

m1 8000 -5.3256329e-01 14000 -4.6743671e-01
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

