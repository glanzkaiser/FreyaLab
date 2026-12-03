* FreyaLab 2nm GAA-FET (RibbonFET) CMOS Inverter Benchmark
* Nodes: 0=GND, 1=VDD, 2=IN, 3=OUT

VDD 1 0 DC 0.8
VIN 2 0 PULSE(0.0 0.8 10p 5p 5p 40p 100p)

* Complementary GAA Nanosheet Pair (GEOMOD=2, L=12nm, WSHEET=25nm, TFIN=6nm)
MP1 3 2 1 1 PGAA L=12n WSHEET=25n TFIN=6n NFIN=3
MN1 3 2 0 0 NGAA L=12n WSHEET=25n TFIN=6n NFIN=3

* Output Interconnect Load Capacitance
CL 3 0 2f

.DC VIN 0.0 0.8 0.05
.TRAN 1p 120p
.END
