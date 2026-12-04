/* Generated from Sextant Events (pages/events.html) by build-core.js. Do not edit. */
const self = globalThis; const window = undefined;


/* sfcif2mtz.js — PDB structure-factor mmCIF (*-sf.cif) → MTZ, so that every Sextant program can load deposited
 * diffraction data wherever it takes an MTZ. Reads the first data block with measured data (_refln loop):
 * amplitudes (F_meas_au), intensities (intensity_meas or F_squared_meas), anomalous pairs (pdbx_F_plus/minus,
 * pdbx_I_plus/minus), map coefficients (pdbx_FWT/PHWT, pdbx_DELFWT/DELPHWT) and the free set (status 'f' or
 * pdbx_r_free_flag). Intensities without amplitudes are turned into F by French–Wilson (acentric prior per shell).
 * Space-group operators come from an embedded table of the 65 Sohncke groups (all settings), or from the file. */
(function (G) {
  'use strict';
  const SG = [[1,"P 1","P 1","P1",1,"PG1",["x,y,z"]],[3,"P 1 2 1","P 1 2 1","P2",3,"PG2",["x,y,z","-x,y,-z"]],[3,"P 1 1 2","P 1 1 2","P112",1003,"PG2",["x,y,z","-x,-y,z"]],[3,"P 2 1 1","P 2 1 1","P211",0,"PG2",["x,y,z","x,-y,-z"]],[4,"P 1 21 1","P 1 21 1","P21",4,"PG2",["x,y,z","-x,y+1/2,-z"]],[4,"P 1 1 21","P 1 1 21","P1121",1004,"PG2",["x,y,z","-x,-y,z+1/2"]],[4,"P 21 1 1","P 21 1 1","P2111",0,"PG2",["x,y,z","x+1/2,-y,-z"]],[5,"C 1 2 1","C 1 2 1","C2",5,"PG2",["x,y,z","-x,y,-z","x+1/2,y+1/2,z","-x+1/2,y+1/2,-z"]],[5,"A 1 2 1","A 1 2 1","A2",2005,"PG2",["x,y,z","-x,y,-z","x,y+1/2,z+1/2","-x,y+1/2,-z+1/2"]],[5,"I 1 2 1","I 1 2 1","I2",4005,"PG2",["x,y,z","-x,y,-z","x+1/2,y+1/2,z+1/2","-x+1/2,y+1/2,-z+1/2"]],[5,"A 1 1 2","A 1 1 2","A112",0,"PG2",["x,y,z","-x,-y,z","x,y+1/2,z+1/2","-x,-y+1/2,z+1/2"]],[5,"B 1 1 2","B 1 1 2","B112",1005,"PG2",["x,y,z","-x,-y,z","x+1/2,y,z+1/2","-x+1/2,-y,z+1/2"]],[5,"I 1 1 2","I 1 1 2","I112",0,"PG2",["x,y,z","-x,-y,z","x+1/2,y+1/2,z+1/2","-x+1/2,-y+1/2,z+1/2"]],[5,"B 2 1 1","B 2 1 1","B211",0,"PG2",["x,y,z","x,-y,-z","x+1/2,y,z+1/2","x+1/2,-y,-z+1/2"]],[5,"C 2 1 1","C 2 1 1","C211",0,"PG2",["x,y,z","x,-y,-z","x+1/2,y+1/2,z","x+1/2,-y+1/2,-z"]],[5,"I 2 1 1","I 2 1 1","I211",0,"PG2",["x,y,z","x,-y,-z","x+1/2,y+1/2,z+1/2","x+1/2,-y+1/2,-z+1/2"]],[16,"P 2 2 2","P 2 2 2","P222",16,"PG222",["x,y,z","-x,-y,z","x,-y,-z","-x,y,-z"]],[17,"P 2 2 21","P 2 2 21","P2221",17,"PG222",["x,y,z","-x,-y,z+1/2","x,-y,-z","-x,y,-z+1/2"]],[17,"P 21 2 2","P 21 2 2","P2122",1017,"PG222",["x,y,z","-x+1/2,-y,z","x+1/2,-y,-z","-x,y,-z"]],[17,"P 2 21 2","P 2 21 2","P2212",2017,"PG222",["x,y,z","-x,-y,z","x,-y+1/2,-z","-x,y+1/2,-z"]],[18,"P 21 21 2","P 21 21 2","P21212",18,"PG222",["x,y,z","-x,-y,z","x+1/2,-y+1/2,-z","-x+1/2,y+1/2,-z"]],[18,"P 2 21 21","P 2 21 21","P22121",3018,"PG222",["x,y,z","-x,-y+1/2,z+1/2","x,-y,-z","-x,y+1/2,-z+1/2"]],[18,"P 21 2 21","P 21 2 21","P21221",2018,"PG222",["x,y,z","-x+1/2,-y,z+1/2","x+1/2,-y,-z+1/2","-x,y,-z"]],[19,"P 21 21 21","P 21 21 21","P212121",19,"PG222",["x,y,z","-x+1/2,-y,z+1/2","x+1/2,-y+1/2,-z","-x,y+1/2,-z+1/2"]],[20,"C 2 2 21","C 2 2 21","C2221",20,"PG222",["x,y,z","-x,-y,z+1/2","x,-y,-z","-x,y,-z+1/2","x+1/2,y+1/2,z","-x+1/2,-y+1/2,z+1/2","x+1/2,-y+1/2,-z","-x+1/2,y+1/2,-z+1/2"]],[20,"A 21 2 2","A 21 2 2","A2122",0,"PG222",["x,y,z","-x+1/2,-y,z","x+1/2,-y,-z","-x,y,-z","x,y+1/2,z+1/2","-x+1/2,-y+1/2,z+1/2","x+1/2,-y+1/2,-z+1/2","-x,y+1/2,-z+1/2"]],[20,"B 2 21 2","B 2 21 2","B2212",0,"PG222",["x,y,z","-x,-y,z","x,-y+1/2,-z","-x,y+1/2,-z","x+1/2,y,z+1/2","-x+1/2,-y,z+1/2","x+1/2,-y+1/2,-z+1/2","-x+1/2,y+1/2,-z+1/2"]],[21,"C 2 2 2","C 2 2 2","C222",21,"PG222",["x,y,z","-x,-y,z","x,-y,-z","-x,y,-z","x+1/2,y+1/2,z","-x+1/2,-y+1/2,z","x+1/2,-y+1/2,-z","-x+1/2,y+1/2,-z"]],[21,"A 2 2 2","A 2 2 2","A222",0,"PG222",["x,y,z","-x,-y,z","x,-y,-z","-x,y,-z","x,y+1/2,z+1/2","-x,-y+1/2,z+1/2","x,-y+1/2,-z+1/2","-x,y+1/2,-z+1/2"]],[21,"B 2 2 2","B 2 2 2","B222",0,"PG222",["x,y,z","-x,-y,z","x,-y,-z","-x,y,-z","x+1/2,y,z+1/2","-x+1/2,-y,z+1/2","x+1/2,-y,-z+1/2","-x+1/2,y,-z+1/2"]],[22,"F 2 2 2","F 2 2 2","F222",22,"PG222",["x,y,z","-x,-y,z","x,-y,-z","-x,y,-z","x,y+1/2,z+1/2","-x,-y+1/2,z+1/2","x,-y+1/2,-z+1/2","-x,y+1/2,-z+1/2","x+1/2,y,z+1/2","-x+1/2,-y,z+1/2","x+1/2,-y,-z+1/2","-x+1/2,y,-z+1/2","x+1/2,y+1/2,z","-x+1/2,-y+1/2,z","x+1/2,-y+1/2,-z","-x+1/2,y+1/2,-z"]],[23,"I 2 2 2","I 2 2 2","I222",23,"PG222",["x,y,z","-x,-y,z","x,-y,-z","-x,y,-z","x+1/2,y+1/2,z+1/2","-x+1/2,-y+1/2,z+1/2","x+1/2,-y+1/2,-z+1/2","-x+1/2,y+1/2,-z+1/2"]],[24,"I 21 21 21","I 21 21 21","I212121",24,"PG222",["x,y,z","-x,-y+1/2,z","x,-y,-z+1/2","-x,y+1/2,-z+1/2","x+1/2,y+1/2,z+1/2","-x+1/2,-y,z+1/2","x+1/2,-y+1/2,-z","-x+1/2,y,-z"]],[75,"P 4","P 4","P4",75,"PG4",["x,y,z","-y,x,z","-x,-y,z","y,-x,z"]],[76,"P 41","P 41","P41",76,"PG4",["x,y,z","-y,x,z+1/4","-x,-y,z+1/2","y,-x,z+3/4"]],[77,"P 42","P 42","P42",77,"PG4",["x,y,z","-y,x,z+1/2","-x,-y,z","y,-x,z+1/2"]],[78,"P 43","P 43","P43",78,"PG4",["x,y,z","-y,x,z+3/4","-x,-y,z+1/2","y,-x,z+1/4"]],[79,"I 4","I 4","I4",79,"PG4",["x,y,z","-y,x,z","-x,-y,z","y,-x,z","x+1/2,y+1/2,z+1/2","-y+1/2,x+1/2,z+1/2","-x+1/2,-y+1/2,z+1/2","y+1/2,-x+1/2,z+1/2"]],[80,"I 41","I 41","I41",80,"PG4",["x,y,z","-y,x+1/2,z+1/4","-x+1/2,-y+1/2,z+1/2","y+1/2,-x,z+3/4","x+1/2,y+1/2,z+1/2","-y+1/2,x,z+3/4","-x,-y,z","y,-x+1/2,z+1/4"]],[89,"P 4 2 2","P 4 2 2","P422",89,"PG422",["x,y,z","-y,x,z","-x,-y,z","y,-x,z","x,-y,-z","-y,-x,-z","-x,y,-z","y,x,-z"]],[90,"P 4 21 2","P 4 21 2","P4212",90,"PG422",["x,y,z","-y+1/2,x+1/2,z","-x,-y,z","y+1/2,-x+1/2,z","x+1/2,-y+1/2,-z","-y,-x,-z","-x+1/2,y+1/2,-z","y,x,-z"]],[91,"P 41 2 2","P 41 2 2","P4122",91,"PG422",["x,y,z","-y,x,z+1/4","-x,-y,z+1/2","y,-x,z+3/4","x,-y,-z+1/2","-y,-x,-z+1/4","-x,y,-z","y,x,-z+3/4"]],[92,"P 41 21 2","P 41 21 2","P41212",92,"PG422",["x,y,z","-y+1/2,x+1/2,z+1/4","-x,-y,z+1/2","y+1/2,-x+1/2,z+3/4","x+1/2,-y+1/2,-z+3/4","-y,-x,-z+1/2","-x+1/2,y+1/2,-z+1/4","y,x,-z"]],[93,"P 42 2 2","P 42 2 2","P4222",93,"PG422",["x,y,z","-y,x,z+1/2","-x,-y,z","y,-x,z+1/2","x,-y,-z","-y,-x,-z+1/2","-x,y,-z","y,x,-z+1/2"]],[94,"P 42 21 2","P 42 21 2","P42212",94,"PG422",["x,y,z","-y+1/2,x+1/2,z+1/2","-x,-y,z","y+1/2,-x+1/2,z+1/2","x+1/2,-y+1/2,-z+1/2","-y,-x,-z","-x+1/2,y+1/2,-z+1/2","y,x,-z"]],[95,"P 43 2 2","P 43 2 2","P4322",95,"PG422",["x,y,z","-y,x,z+3/4","-x,-y,z+1/2","y,-x,z+1/4","x,-y,-z+1/2","-y,-x,-z+3/4","-x,y,-z","y,x,-z+1/4"]],[96,"P 43 21 2","P 43 21 2","P43212",96,"PG422",["x,y,z","-y+1/2,x+1/2,z+3/4","-x,-y,z+1/2","y+1/2,-x+1/2,z+1/4","x+1/2,-y+1/2,-z+1/4","-y,-x,-z+1/2","-x+1/2,y+1/2,-z+3/4","y,x,-z"]],[97,"I 4 2 2","I 4 2 2","I422",97,"PG422",["x,y,z","-y,x,z","-x,-y,z","y,-x,z","x,-y,-z","-y,-x,-z","-x,y,-z","y,x,-z","x+1/2,y+1/2,z+1/2","-y+1/2,x+1/2,z+1/2","-x+1/2,-y+1/2,z+1/2","y+1/2,-x+1/2,z+1/2","x+1/2,-y+1/2,-z+1/2","-y+1/2,-x+1/2,-z+1/2","-x+1/2,y+1/2,-z+1/2","y+1/2,x+1/2,-z+1/2"]],[98,"I 41 2 2","I 41 2 2","I4122",98,"PG422",["x,y,z","-y,x+1/2,z+1/4","-x+1/2,-y+1/2,z+1/2","y+1/2,-x,z+3/4","x,-y+1/2,-z+1/4","-y,-x,-z","-x+1/2,y,-z+3/4","y+1/2,x+1/2,-z+1/2","x+1/2,y+1/2,z+1/2","-y+1/2,x,z+3/4","-x,-y,z","y,-x+1/2,z+1/4","x+1/2,-y,-z+3/4","-y+1/2,-x+1/2,-z+1/2","-x,y+1/2,-z+1/4","y,x,-z"]],[143,"P 3","P 3","P3",143,"PG3",["x,y,z","-y,x-y,z","-x+y,-x,z"]],[144,"P 31","P 31","P31",144,"PG3",["x,y,z","-y,x-y,z+1/3","-x+y,-x,z+2/3"]],[145,"P 32","P 32","P32",145,"PG3",["x,y,z","-y,x-y,z+2/3","-x+y,-x,z+1/3"]],[146,"R 3:H","H 3","H3",146,"PG3",["x,y,z","-y,x-y,z","-x+y,-x,z","x+2/3,y+1/3,z+1/3","-y+2/3,x-y+1/3,z+1/3","-x+y+2/3,-x+1/3,z+1/3","x+1/3,y+2/3,z+2/3","-y+1/3,x-y+2/3,z+2/3","-x+y+1/3,-x+2/3,z+2/3"]],[146,"R 3:R","R 3","R3",1146,"PG3",["x,y,z","z,x,y","y,z,x"]],[149,"P 3 1 2","P 3 1 2","P312",149,"PG32",["x,y,z","-y,x-y,z","-x+y,-x,z","-y,-x,-z","-x+y,y,-z","x,x-y,-z"]],[150,"P 3 2 1","P 3 2 1","P321",150,"PG32",["x,y,z","-y,x-y,z","-x+y,-x,z","y,x,-z","x-y,-y,-z","-x,-x+y,-z"]],[151,"P 31 1 2","P 31 1 2","P3112",151,"PG32",["x,y,z","-y,x-y,z+1/3","-x+y,-x,z+2/3","-y,-x,-z+2/3","-x+y,y,-z+1/3","x,x-y,-z"]],[152,"P 31 2 1","P 31 2 1","P3121",152,"PG32",["x,y,z","-y,x-y,z+1/3","-x+y,-x,z+2/3","y,x,-z","x-y,-y,-z+2/3","-x,-x+y,-z+1/3"]],[153,"P 32 1 2","P 32 1 2","P3212",153,"PG32",["x,y,z","-y,x-y,z+2/3","-x+y,-x,z+1/3","-y,-x,-z+1/3","-x+y,y,-z+2/3","x,x-y,-z"]],[154,"P 32 2 1","P 32 2 1","P3221",154,"PG32",["x,y,z","-y,x-y,z+2/3","-x+y,-x,z+1/3","y,x,-z","x-y,-y,-z+1/3","-x,-x+y,-z+2/3"]],[155,"R 3 2:H","H 3 2","H32",155,"PG32",["x,y,z","-y,x-y,z","-x+y,-x,z","y,x,-z","x-y,-y,-z","-x,-x+y,-z","x+2/3,y+1/3,z+1/3","-y+2/3,x-y+1/3,z+1/3","-x+y+2/3,-x+1/3,z+1/3","y+2/3,x+1/3,-z+1/3","x-y+2/3,-y+1/3,-z+1/3","-x+2/3,-x+y+1/3,-z+1/3","x+1/3,y+2/3,z+2/3","-y+1/3,x-y+2/3,z+2/3","-x+y+1/3,-x+2/3,z+2/3","y+1/3,x+2/3,-z+2/3","x-y+1/3,-y+2/3,-z+2/3","-x+1/3,-x+y+2/3,-z+2/3"]],[155,"R 3 2:R","R 3 2","R32",1155,"PG32",["x,y,z","z,x,y","y,z,x","-y,-x,-z","-x,-z,-y","-z,-y,-x"]],[168,"P 6","P 6","P6",168,"PG6",["x,y,z","x-y,x,z","-y,x-y,z","-x,-y,z","-x+y,-x,z","y,-x+y,z"]],[169,"P 61","P 61","P61",169,"PG6",["x,y,z","x-y,x,z+1/6","-y,x-y,z+1/3","-x,-y,z+1/2","-x+y,-x,z+2/3","y,-x+y,z+5/6"]],[170,"P 65","P 65","P65",170,"PG6",["x,y,z","x-y,x,z+5/6","-y,x-y,z+2/3","-x,-y,z+1/2","-x+y,-x,z+1/3","y,-x+y,z+1/6"]],[171,"P 62","P 62","P62",171,"PG6",["x,y,z","x-y,x,z+1/3","-y,x-y,z+2/3","-x,-y,z","-x+y,-x,z+1/3","y,-x+y,z+2/3"]],[172,"P 64","P 64","P64",172,"PG6",["x,y,z","x-y,x,z+2/3","-y,x-y,z+1/3","-x,-y,z","-x+y,-x,z+2/3","y,-x+y,z+1/3"]],[173,"P 63","P 63","P63",173,"PG6",["x,y,z","x-y,x,z+1/2","-y,x-y,z","-x,-y,z+1/2","-x+y,-x,z","y,-x+y,z+1/2"]],[177,"P 6 2 2","P 6 2 2","P622",177,"PG622",["x,y,z","x-y,x,z","-y,x-y,z","-x,-y,z","-x+y,-x,z","y,-x+y,z","-y,-x,-z","-x,-x+y,-z","-x+y,y,-z","y,x,-z","x,x-y,-z","x-y,-y,-z"]],[178,"P 61 2 2","P 61 2 2","P6122",178,"PG622",["x,y,z","x-y,x,z+1/6","-y,x-y,z+1/3","-x,-y,z+1/2","-x+y,-x,z+2/3","y,-x+y,z+5/6","-y,-x,-z+5/6","-x,-x+y,-z+2/3","-x+y,y,-z+1/2","y,x,-z+1/3","x,x-y,-z+1/6","x-y,-y,-z"]],[179,"P 65 2 2","P 65 2 2","P6522",179,"PG622",["x,y,z","x-y,x,z+5/6","-y,x-y,z+2/3","-x,-y,z+1/2","-x+y,-x,z+1/3","y,-x+y,z+1/6","-y,-x,-z+1/6","-x,-x+y,-z+1/3","-x+y,y,-z+1/2","y,x,-z+2/3","x,x-y,-z+5/6","x-y,-y,-z"]],[180,"P 62 2 2","P 62 2 2","P6222",180,"PG622",["x,y,z","x-y,x,z+1/3","-y,x-y,z+2/3","-x,-y,z","-x+y,-x,z+1/3","y,-x+y,z+2/3","-y,-x,-z+2/3","-x,-x+y,-z+1/3","-x+y,y,-z","y,x,-z+2/3","x,x-y,-z+1/3","x-y,-y,-z"]],[181,"P 64 2 2","P 64 2 2","P6422",181,"PG622",["x,y,z","x-y,x,z+2/3","-y,x-y,z+1/3","-x,-y,z","-x+y,-x,z+2/3","y,-x+y,z+1/3","-y,-x,-z+1/3","-x,-x+y,-z+2/3","-x+y,y,-z","y,x,-z+1/3","x,x-y,-z+2/3","x-y,-y,-z"]],[182,"P 63 2 2","P 63 2 2","P6322",182,"PG622",["x,y,z","x-y,x,z+1/2","-y,x-y,z","-x,-y,z+1/2","-x+y,-x,z","y,-x+y,z+1/2","-y,-x,-z+1/2","-x,-x+y,-z","-x+y,y,-z+1/2","y,x,-z","x,x-y,-z+1/2","x-y,-y,-z"]],[195,"P 2 3","P 2 3","P23",195,"PG23",["x,y,z","-x,-y,z","x,-y,-z","-x,y,-z","z,x,y","z,-x,-y","-z,x,-y","-z,-x,y","y,z,x","-y,z,-x","-y,-z,x","y,-z,-x"]],[196,"F 2 3","F 2 3","F23",196,"PG23",["x,y,z","-x,-y,z","x,-y,-z","-x,y,-z","z,x,y","z,-x,-y","-z,x,-y","-z,-x,y","y,z,x","-y,z,-x","-y,-z,x","y,-z,-x","x,y+1/2,z+1/2","-x,-y+1/2,z+1/2","x,-y+1/2,-z+1/2","-x,y+1/2,-z+1/2","z,x+1/2,y+1/2","z,-x+1/2,-y+1/2","-z,x+1/2,-y+1/2","-z,-x+1/2,y+1/2","y,z+1/2,x+1/2","-y,z+1/2,-x+1/2","-y,-z+1/2,x+1/2","y,-z+1/2,-x+1/2","x+1/2,y,z+1/2","-x+1/2,-y,z+1/2","x+1/2,-y,-z+1/2","-x+1/2,y,-z+1/2","z+1/2,x,y+1/2","z+1/2,-x,-y+1/2","-z+1/2,x,-y+1/2","-z+1/2,-x,y+1/2","y+1/2,z,x+1/2","-y+1/2,z,-x+1/2","-y+1/2,-z,x+1/2","y+1/2,-z,-x+1/2","x+1/2,y+1/2,z","-x+1/2,-y+1/2,z","x+1/2,-y+1/2,-z","-x+1/2,y+1/2,-z","z+1/2,x+1/2,y","z+1/2,-x+1/2,-y","-z+1/2,x+1/2,-y","-z+1/2,-x+1/2,y","y+1/2,z+1/2,x","-y+1/2,z+1/2,-x","-y+1/2,-z+1/2,x","y+1/2,-z+1/2,-x"]],[197,"I 2 3","I 2 3","I23",197,"PG23",["x,y,z","-x,-y,z","x,-y,-z","-x,y,-z","z,x,y","z,-x,-y","-z,x,-y","-z,-x,y","y,z,x","-y,z,-x","-y,-z,x","y,-z,-x","x+1/2,y+1/2,z+1/2","-x+1/2,-y+1/2,z+1/2","x+1/2,-y+1/2,-z+1/2","-x+1/2,y+1/2,-z+1/2","z+1/2,x+1/2,y+1/2","z+1/2,-x+1/2,-y+1/2","-z+1/2,x+1/2,-y+1/2","-z+1/2,-x+1/2,y+1/2","y+1/2,z+1/2,x+1/2","-y+1/2,z+1/2,-x+1/2","-y+1/2,-z+1/2,x+1/2","y+1/2,-z+1/2,-x+1/2"]],[198,"P 21 3","P 21 3","P213",198,"PG23",["x,y,z","-x+1/2,-y,z+1/2","x+1/2,-y+1/2,-z","-x,y+1/2,-z+1/2","z,x,y","z+1/2,-x+1/2,-y","-z,x+1/2,-y+1/2","-z+1/2,-x,y+1/2","y,z,x","-y,z+1/2,-x+1/2","-y+1/2,-z,x+1/2","y+1/2,-z+1/2,-x"]],[199,"I 21 3","I 21 3","I213",199,"PG23",["x,y,z","-x,-y+1/2,z","x,-y,-z+1/2","-x,y+1/2,-z+1/2","z,x,y","z,-x,-y+1/2","-z+1/2,x,-y","-z+1/2,-x,y+1/2","y,z,x","-y+1/2,z,-x","-y,-z+1/2,x","y+1/2,-z+1/2,-x","x+1/2,y+1/2,z+1/2","-x+1/2,-y,z+1/2","x+1/2,-y+1/2,-z","-x+1/2,y,-z","z+1/2,x+1/2,y+1/2","z+1/2,-x+1/2,-y","-z,x+1/2,-y+1/2","-z,-x+1/2,y","y+1/2,z+1/2,x+1/2","-y,z+1/2,-x+1/2","-y+1/2,-z,x+1/2","y,-z,-x+1/2"]],[207,"P 4 3 2","P 4 3 2","P432",207,"PG432",["x,y,z","-y,x,z","-x,-y,z","y,-x,z","x,-y,-z","-y,-x,-z","-x,y,-z","y,x,-z","z,x,y","z,-y,x","z,-x,-y","z,y,-x","-z,x,-y","-z,-y,-x","-z,-x,y","-z,y,x","-x,z,y","y,z,x","x,z,-y","-y,z,-x","-x,-z,-y","y,-z,-x","x,-z,y","-y,-z,x"]],[208,"P 42 3 2","P 42 3 2","P4232",208,"PG432",["x,y,z","-y+1/2,x+1/2,z+1/2","-x,-y,z","y+1/2,-x+1/2,z+1/2","x,-y,-z","-y+1/2,-x+1/2,-z+1/2","-x,y,-z","y+1/2,x+1/2,-z+1/2","z,x,y","z+1/2,-y+1/2,x+1/2","z,-x,-y","z+1/2,y+1/2,-x+1/2","-z,x,-y","-z+1/2,-y+1/2,-x+1/2","-z,-x,y","-z+1/2,y+1/2,x+1/2","-x+1/2,z+1/2,y+1/2","y,z,x","x+1/2,z+1/2,-y+1/2","-y,z,-x","-x+1/2,-z+1/2,-y+1/2","y,-z,-x","x+1/2,-z+1/2,y+1/2","-y,-z,x"]],[209,"F 4 3 2","F 4 3 2","F432",209,"PG432",["x,y,z","-y,x,z","-x,-y,z","y,-x,z","x,-y,-z","-y,-x,-z","-x,y,-z","y,x,-z","z,x,y","z,-y,x","z,-x,-y","z,y,-x","-z,x,-y","-z,-y,-x","-z,-x,y","-z,y,x","-x,z,y","y,z,x","x,z,-y","-y,z,-x","-x,-z,-y","y,-z,-x","x,-z,y","-y,-z,x","x,y+1/2,z+1/2","-y,x+1/2,z+1/2","-x,-y+1/2,z+1/2","y,-x+1/2,z+1/2","x,-y+1/2,-z+1/2","-y,-x+1/2,-z+1/2","-x,y+1/2,-z+1/2","y,x+1/2,-z+1/2","z,x+1/2,y+1/2","z,-y+1/2,x+1/2","z,-x+1/2,-y+1/2","z,y+1/2,-x+1/2","-z,x+1/2,-y+1/2","-z,-y+1/2,-x+1/2","-z,-x+1/2,y+1/2","-z,y+1/2,x+1/2","-x,z+1/2,y+1/2","y,z+1/2,x+1/2","x,z+1/2,-y+1/2","-y,z+1/2,-x+1/2","-x,-z+1/2,-y+1/2","y,-z+1/2,-x+1/2","x,-z+1/2,y+1/2","-y,-z+1/2,x+1/2","x+1/2,y,z+1/2","-y+1/2,x,z+1/2","-x+1/2,-y,z+1/2","y+1/2,-x,z+1/2","x+1/2,-y,-z+1/2","-y+1/2,-x,-z+1/2","-x+1/2,y,-z+1/2","y+1/2,x,-z+1/2","z+1/2,x,y+1/2","z+1/2,-y,x+1/2","z+1/2,-x,-y+1/2","z+1/2,y,-x+1/2","-z+1/2,x,-y+1/2","-z+1/2,-y,-x+1/2","-z+1/2,-x,y+1/2","-z+1/2,y,x+1/2","-x+1/2,z,y+1/2","y+1/2,z,x+1/2","x+1/2,z,-y+1/2","-y+1/2,z,-x+1/2","-x+1/2,-z,-y+1/2","y+1/2,-z,-x+1/2","x+1/2,-z,y+1/2","-y+1/2,-z,x+1/2","x+1/2,y+1/2,z","-y+1/2,x+1/2,z","-x+1/2,-y+1/2,z","y+1/2,-x+1/2,z","x+1/2,-y+1/2,-z","-y+1/2,-x+1/2,-z","-x+1/2,y+1/2,-z","y+1/2,x+1/2,-z","z+1/2,x+1/2,y","z+1/2,-y+1/2,x","z+1/2,-x+1/2,-y","z+1/2,y+1/2,-x","-z+1/2,x+1/2,-y","-z+1/2,-y+1/2,-x","-z+1/2,-x+1/2,y","-z+1/2,y+1/2,x","-x+1/2,z+1/2,y","y+1/2,z+1/2,x","x+1/2,z+1/2,-y","-y+1/2,z+1/2,-x","-x+1/2,-z+1/2,-y","y+1/2,-z+1/2,-x","x+1/2,-z+1/2,y","-y+1/2,-z+1/2,x"]],[210,"F 41 3 2","F 41 3 2","F4132",210,"PG432",["x,y,z","-y+1/4,x+1/4,z+1/4","-x,-y+1/2,z+1/2","y+3/4,-x+1/4,z+3/4","x,-y,-z","-y+1/4,-x+3/4,-z+3/4","-x,y+1/2,-z+1/2","y+3/4,x+3/4,-z+1/4","z,x,y","z+1/4,-y+1/4,x+1/4","z+1/2,-x,-y+1/2","z+3/4,y+3/4,-x+1/4","-z,x,-y","-z+3/4,-y+1/4,-x+3/4","-z+1/2,-x,y+1/2","-z+1/4,y+3/4,x+3/4","-x+1/4,z+1/4,y+1/4","y,z+1/2,x+1/2","x+1/4,z+3/4,-y+3/4","-y+1/2,z,-x+1/2","-x+1/4,-z+1/4,-y+1/4","y,-z,-x","x+1/4,-z+3/4,y+3/4","-y+1/2,-z+1/2,x","x,y+1/2,z+1/2","-y+1/4,x+3/4,z+3/4","-x,-y,z","y+3/4,-x+3/4,z+1/4","x,-y+1/2,-z+1/2","-y+1/4,-x+1/4,-z+1/4","-x,y,-z","y+3/4,x+1/4,-z+3/4","z,x+1/2,y+1/2","z+1/4,-y+3/4,x+3/4","z+1/2,-x+1/2,-y","z+3/4,y+1/4,-x+3/4","-z,x+1/2,-y+1/2","-z+3/4,-y+3/4,-x+1/4","-z+1/2,-x+1/2,y","-z+1/4,y+1/4,x+1/4","-x+1/4,z+3/4,y+3/4","y,z,x","x+1/4,z+1/4,-y+1/4","-y+1/2,z+1/2,-x","-x+1/4,-z+3/4,-y+3/4","y,-z+1/2,-x+1/2","x+1/4,-z+1/4,y+1/4","-y+1/2,-z,x+1/2","x+1/2,y,z+1/2","-y+3/4,x+1/4,z+3/4","-x+1/2,-y+1/2,z","y+1/4,-x+1/4,z+1/4","x+1/2,-y,-z+1/2","-y+3/4,-x+3/4,-z+1/4","-x+1/2,y+1/2,-z","y+1/4,x+3/4,-z+3/4","z+1/2,x,y+1/2","z+3/4,-y+1/4,x+3/4","z,-x,-y","z+1/4,y+3/4,-x+3/4","-z+1/2,x,-y+1/2","-z+1/4,-y+1/4,-x+1/4","-z,-x,y","-z+3/4,y+3/4,x+1/4","-x+3/4,z+1/4,y+3/4","y+1/2,z+1/2,x","x+3/4,z+3/4,-y+1/4","-y,z,-x","-x+3/4,-z+1/4,-y+3/4","y+1/2,-z,-x+1/2","x+3/4,-z+3/4,y+1/4","-y,-z+1/2,x+1/2","x+1/2,y+1/2,z","-y+3/4,x+3/4,z+1/4","-x+1/2,-y,z+1/2","y+1/4,-x+3/4,z+3/4","x+1/2,-y+1/2,-z","-y+3/4,-x+1/4,-z+3/4","-x+1/2,y,-z+1/2","y+1/4,x+1/4,-z+1/4","z+1/2,x+1/2,y","z+3/4,-y+3/4,x+1/4","z,-x+1/2,-y+1/2","z+1/4,y+1/4,-x+1/4","-z+1/2,x+1/2,-y","-z+1/4,-y+3/4,-x+3/4","-z,-x+1/2,y+1/2","-z+3/4,y+1/4,x+3/4","-x+3/4,z+3/4,y+1/4","y+1/2,z,x+1/2","x+3/4,z+1/4,-y+3/4","-y,z+1/2,-x+1/2","-x+3/4,-z+3/4,-y+1/4","y+1/2,-z+1/2,-x","x+3/4,-z+1/4,y+3/4","-y,-z,x"]],[211,"I 4 3 2","I 4 3 2","I432",211,"PG432",["x,y,z","-y,x,z","-x,-y,z","y,-x,z","x,-y,-z","-y,-x,-z","-x,y,-z","y,x,-z","z,x,y","z,-y,x","z,-x,-y","z,y,-x","-z,x,-y","-z,-y,-x","-z,-x,y","-z,y,x","-x,z,y","y,z,x","x,z,-y","-y,z,-x","-x,-z,-y","y,-z,-x","x,-z,y","-y,-z,x","x+1/2,y+1/2,z+1/2","-y+1/2,x+1/2,z+1/2","-x+1/2,-y+1/2,z+1/2","y+1/2,-x+1/2,z+1/2","x+1/2,-y+1/2,-z+1/2","-y+1/2,-x+1/2,-z+1/2","-x+1/2,y+1/2,-z+1/2","y+1/2,x+1/2,-z+1/2","z+1/2,x+1/2,y+1/2","z+1/2,-y+1/2,x+1/2","z+1/2,-x+1/2,-y+1/2","z+1/2,y+1/2,-x+1/2","-z+1/2,x+1/2,-y+1/2","-z+1/2,-y+1/2,-x+1/2","-z+1/2,-x+1/2,y+1/2","-z+1/2,y+1/2,x+1/2","-x+1/2,z+1/2,y+1/2","y+1/2,z+1/2,x+1/2","x+1/2,z+1/2,-y+1/2","-y+1/2,z+1/2,-x+1/2","-x+1/2,-z+1/2,-y+1/2","y+1/2,-z+1/2,-x+1/2","x+1/2,-z+1/2,y+1/2","-y+1/2,-z+1/2,x+1/2"]],[212,"P 43 3 2","P 43 3 2","P4332",212,"PG432",["x,y,z","-y+3/4,x+1/4,z+3/4","-x+1/2,-y,z+1/2","y+3/4,-x+3/4,z+1/4","x+1/2,-y+1/2,-z","-y+1/4,-x+1/4,-z+1/4","-x,y+1/2,-z+1/2","y+1/4,x+3/4,-z+3/4","z,x,y","z+3/4,-y+3/4,x+1/4","z+1/2,-x+1/2,-y","z+1/4,y+3/4,-x+3/4","-z,x+1/2,-y+1/2","-z+1/4,-y+1/4,-x+1/4","-z+1/2,-x,y+1/2","-z+3/4,y+1/4,x+3/4","-x+3/4,z+1/4,y+3/4","y,z,x","x+1/4,z+3/4,-y+3/4","-y,z+1/2,-x+1/2","-x+1/4,-z+1/4,-y+1/4","y+1/2,-z+1/2,-x","x+3/4,-z+3/4,y+1/4","-y+1/2,-z,x+1/2"]],[213,"P 41 3 2","P 41 3 2","P4132",213,"PG432",["x,y,z","-y+1/4,x+3/4,z+1/4","-x+1/2,-y,z+1/2","y+1/4,-x+1/4,z+3/4","x+1/2,-y+1/2,-z","-y+3/4,-x+3/4,-z+3/4","-x,y+1/2,-z+1/2","y+3/4,x+1/4,-z+1/4","z,x,y","z+1/4,-y+1/4,x+3/4","z+1/2,-x+1/2,-y","z+3/4,y+1/4,-x+1/4","-z,x+1/2,-y+1/2","-z+3/4,-y+3/4,-x+3/4","-z+1/2,-x,y+1/2","-z+1/4,y+3/4,x+1/4","-x+1/4,z+3/4,y+1/4","y,z,x","x+3/4,z+1/4,-y+1/4","-y,z+1/2,-x+1/2","-x+3/4,-z+3/4,-y+3/4","y+1/2,-z+1/2,-x","x+1/4,-z+1/4,y+3/4","-y+1/2,-z,x+1/2"]],[214,"I 41 3 2","I 41 3 2","I4132",214,"PG432",["x,y,z","-y+1/4,x+3/4,z+1/4","-x+1/2,-y,z+1/2","y+1/4,-x+1/4,z+3/4","x,-y,-z+1/2","-y+1/4,-x+1/4,-z+1/4","-x+1/2,y,-z","y+1/4,x+3/4,-z+3/4","z,x,y","z+1/4,-y+1/4,x+3/4","z+1/2,-x+1/2,-y","z+3/4,y+1/4,-x+1/4","-z+1/2,x,-y","-z+1/4,-y+1/4,-x+1/4","-z,-x+1/2,y","-z+3/4,y+1/4,x+3/4","-x+1/4,z+3/4,y+1/4","y,z,x","x+3/4,z+1/4,-y+1/4","-y,z+1/2,-x+1/2","-x+1/4,-z+1/4,-y+1/4","y,-z,-x+1/2","x+3/4,-z+3/4,y+1/4","-y,-z+1/2,x","x+1/2,y+1/2,z+1/2","-y+3/4,x+1/4,z+3/4","-x,-y+1/2,z","y+3/4,-x+3/4,z+1/4","x+1/2,-y+1/2,-z","-y+3/4,-x+3/4,-z+3/4","-x,y+1/2,-z+1/2","y+3/4,x+1/4,-z+1/4","z+1/2,x+1/2,y+1/2","z+3/4,-y+3/4,x+1/4","z,-x,-y+1/2","z+1/4,y+3/4,-x+3/4","-z,x+1/2,-y+1/2","-z+3/4,-y+3/4,-x+3/4","-z+1/2,-x,y+1/2","-z+1/4,y+3/4,x+1/4","-x+3/4,z+1/4,y+3/4","y+1/2,z+1/2,x+1/2","x+1/4,z+3/4,-y+3/4","-y+1/2,z,-x","-x+3/4,-z+3/4,-y+3/4","y+1/2,-z+1/2,-x","x+1/4,-z+1/4,y+3/4","-y+1/2,-z,x+1/2"]],[5,"I 1 21 1","I 1 21 1","I21",5005,"PG2",["x,y,z","-x,y+1/2,-z","x+1/2,y+1/2,z+1/2","-x+1/2,y,-z+1/2"]],[5,"C 1 21 1","C 1 21 1","C21",3005,"PG2",["x,y,z","-x,y+1/2,-z","x+1/2,y+1/2,z","-x+1/2,y,-z"]],[18,"P 21212(a)","P 21212(a)","P21212(a)",1018,"PG222",["x,y,z","-x+1/2,-y+1/2,z","x+1/2,-y,-z","-x,y+1/2,-z"]],[20,"C 2 2 21a)","C 2 2 21a)","C2221a)",1020,"PG222",["x,y,z","-x+1/2,-y,z+1/2","x,-y,-z","-x+1/2,y,-z+1/2","x+1/2,y+1/2,z","-x,-y+1/2,z+1/2","x+1/2,-y+1/2,-z","-x,y+1/2,-z+1/2"]],[21,"C 2 2 2a","C 2 2 2a","C222a",1021,"PG222",["x,y,z","-x+1/2,-y+1/2,z","x,-y+1/2,-z","-x+1/2,y,-z","x+1/2,y+1/2,z","-x,-y,z","x+1/2,-y,-z","-x,y+1/2,-z"]],[22,"F 2 2 2a","F 2 2 2a","F222a",1022,"PG222",["x,y,z","-x,-y,z","x,-y,-z+1/2","-x,y,-z+1/2","x,y+1/2,z+1/2","-x,-y+1/2,z+1/2","x,-y+1/2,-z","-x,y+1/2,-z","x+1/2,y,z+1/2","-x+1/2,-y,z+1/2","x+1/2,-y,-z","-x+1/2,y,-z","x+1/2,y+1/2,z","-x+1/2,-y+1/2,z","x+1/2,-y+1/2,-z+1/2","-x+1/2,y+1/2,-z+1/2"]],[23,"I 2 2 2a","I 2 2 2a","I222a",1023,"PG222",["x,y,z","-x+1/2,-y+1/2,z","x,-y+1/2,-z+1/2","-x+1/2,y,-z+1/2","x+1/2,y+1/2,z+1/2","-x,-y,z+1/2","x+1/2,-y,-z","-x,y+1/2,-z"]],[94,"P 42 21 2a","P 42 21 2a","P42212a",1094,"PG422",["x,y,z","-y,x+1/2,z+1/2","-x+1/2,-y+1/2,z","y+1/2,-x,z+1/2","x+1/2,-y,-z","-y+1/2,-x+1/2,-z+1/2","-x,y+1/2,-z","y,x,-z+1/2"]],[197,"I 2 3a","I 2 3a","I23a",1197,"PG23",["x,y,z","-x+1/2,-y+1/2,z","x,-y+1/2,-z+1/2","-x+1/2,y,-z+1/2","z,x,y","z,-x+1/2,-y+1/2","-z+1/2,x,-y+1/2","-z+1/2,-x+1/2,y","y,z,x","-y+1/2,z,-x+1/2","-y+1/2,-z+1/2,x","y,-z+1/2,-x+1/2","x+1/2,y+1/2,z+1/2","-x,-y,z+1/2","x+1/2,-y,-z","-x,y+1/2,-z","z+1/2,x+1/2,y+1/2","z+1/2,-x,-y","-z,x+1/2,-y","-z,-x,y+1/2","y+1/2,z+1/2,x+1/2","-y,z+1/2,-x","-y,-z,x+1/2","y+1/2,-z,-x"]],[1,"A 1","A 1","A1",0,"PG1",["x,y,z","x,y+1/2,z+1/2"]],[1,"B 1","B 1","B1",0,"PG1",["x,y,z","x+1/2,y,z+1/2"]],[1,"C 1","C 1","C1",0,"PG1",["x,y,z","x+1/2,y+1/2,z"]],[1,"F 1","F 1","F1",0,"PG1",["x,y,z","x,y+1/2,z+1/2","x+1/2,y,z+1/2","x+1/2,y+1/2,z"]],[1,"I 1","I 1","I1",0,"PG1",["x,y,z","x+1/2,y+1/2,z+1/2"]],[3,"B 1 2 1","B 1 2 1","B2",0,"PG2",["x,y,z","-x,y,-z","x+1/2,y,z+1/2","-x+1/2,y,-z+1/2"]],[3,"C 1 1 2","C 1 1 2","C112",0,"PG2",["x,y,z","-x,-y,z","x+1/2,y+1/2,z","-x+1/2,-y+1/2,z"]],[4,"B 1 21 1","B 1 21 1","B21",0,"PG2",["x,y,z","-x,y+1/2,-z","x+1/2,y,z+1/2","-x+1/2,y+1/2,-z+1/2"]],[4,"C 1 1 21","C 1 1 21","C1121",0,"PG2",["x,y,z","-x,-y,z+1/2","x+1/2,y+1/2,z","-x+1/2,-y+1/2,z+1/2"]],[5,"F 1 2 1","F 1 2 1","F2",0,"PG2",["x,y,z","-x,y,-z","x,y+1/2,z+1/2","-x,y+1/2,-z+1/2","x+1/2,y,z+1/2","-x+1/2,y,-z+1/2","x+1/2,y+1/2,z","-x+1/2,y+1/2,-z"]],[89,"C 4 2 2","C 4 2 2","C422",0,"PG422",["x,y,z","-y,x,z","-x,-y,z","y,-x,z","x,-y,-z","-y,-x,-z","-x,y,-z","y,x,-z","x+1/2,y+1/2,z","-y+1/2,x+1/2,z","-x+1/2,-y+1/2,z","y+1/2,-x+1/2,z","x+1/2,-y+1/2,-z","-y+1/2,-x+1/2,-z","-x+1/2,y+1/2,-z","y+1/2,x+1/2,-z"]],[90,"C 4 2 21","C 4 2 21","C4221",0,"PG422",["x,y,z","-y+1/2,x,z","-x+1/2,-y+1/2,z","y,-x+1/2,z","x,-y,-z","-y+1/2,-x,-z","-x+1/2,y+1/2,-z","y,x+1/2,-z","x+1/2,y+1/2,z","-y,x+1/2,z","-x,-y,z","y+1/2,-x,z","x+1/2,-y+1/2,-z","-y,-x+1/2,-z","-x,y,-z","y+1/2,x,-z"]],[97,"F 4 2 2","F 4 2 2","F422",0,"PG422",["x,y,z","-y,x,z","-x,-y,z","y,-x,z","x,-y,-z","-y,-x,-z","-x,y,-z","y,x,-z","x,y+1/2,z+1/2","-y,x+1/2,z+1/2","-x,-y+1/2,z+1/2","y,-x+1/2,z+1/2","x,-y+1/2,-z+1/2","-y,-x+1/2,-z+1/2","-x,y+1/2,-z+1/2","y,x+1/2,-z+1/2","x+1/2,y,z+1/2","-y+1/2,x,z+1/2","-x+1/2,-y,z+1/2","y+1/2,-x,z+1/2","x+1/2,-y,-z+1/2","-y+1/2,-x,-z+1/2","-x+1/2,y,-z+1/2","y+1/2,x,-z+1/2","x+1/2,y+1/2,z","-y+1/2,x+1/2,z","-x+1/2,-y+1/2,z","y+1/2,-x+1/2,z","x+1/2,-y+1/2,-z","-y+1/2,-x+1/2,-z","-x+1/2,y+1/2,-z","y+1/2,x+1/2,-z"]]];
  const norm = (s) => String(s || '').toUpperCase().replace(/[\s_'"]/g, '').replace(/:H$/, '');
  function findSG(name, number) {
    const n = norm(name);
    if (n) {
      for (const t of SG) if (norm(t[1]) === n || norm(t[2]) === n) return t;
      for (const t of SG) if (norm(t[3]) === n) return t;
    }
    if (number > 0) { const t = SG.find((x) => x[0] === Number(number)); if (t) return t; }
    return null;
  }
  // ---------------------------------------------------------------- CIF tokenizer (data blocks, items, loops)
  function tokens(text, start, end) {
    const out = []; let i = start;
    while (i < end) {
      const c = text.charCodeAt(i);
      if (c === 32 || c === 9 || c === 10 || c === 13) { i++; continue; }
      if (c === 35) { while (i < end && text.charCodeAt(i) !== 10) i++; continue; } // # comment
      if (c === 59 && (i === 0 || text.charCodeAt(i - 1) === 10)) { // ;text field;
        const j = text.indexOf('\n;', i + 1); const e = j < 0 ? end : j;
        out.push(text.slice(i + 1, e).trim()); i = e + 2; continue;
      }
      if (c === 39 || c === 34) { // quoted: ends at the same quote followed by whitespace
        let j = i + 1;
        while (j < end && !(text.charCodeAt(j) === c && (j + 1 >= end || /\s/.test(text[j + 1])))) j++;
        out.push(text.slice(i + 1, j)); i = j + 1; continue;
      }
      let j = i; while (j < end) { const d = text.charCodeAt(j); if (d === 32 || d === 9 || d === 10 || d === 13) break; j++; }
      out.push(text.slice(i, j)); i = j;
    }
    return out;
  }
  function parseBlock(tok) {
    const items = {}, loops = {};
    for (let i = 0; i < tok.length;) {
      const t = tok[i];
      if (/^loop_$/i.test(t)) {
        i++; const names = [];
        while (i < tok.length && tok[i][0] === '_') names.push(tok[i++].toLowerCase());
        const cols = names.map(() => []); let k = 0;
        while (i < tok.length && tok[i][0] !== '_' && !/^(loop_|data_|save_)/i.test(tok[i])) { cols[k].push(tok[i++]); k = (k + 1) % names.length; }
        names.forEach((n, q) => { loops[n] = cols[q]; });
      } else if (t[0] === '_') { items[t.toLowerCase()] = tok[i + 1]; i += 2; }
      else i++;
    }
    const get = (n) => (loops[n] ? loops[n] : items[n] !== undefined ? [items[n]] : null);
    return { items, loops, get, val: (n) => { const v = get(n); return v ? v[0] : undefined; } };
  }
  function blocks(text) {
    const starts = []; const re = /^data_\S*/gm; let m;
    while ((m = re.exec(text)) !== null) starts.push(m.index);
    if (!starts.length) starts.push(0);
    return starts.map((s, i) => ({ start: s, end: i + 1 < starts.length ? starts[i + 1] : text.length, name: (text.slice(s, s + 80).match(/^data_(\S*)/) || [])[1] || '' }));
  }
  const num = (v) => (v === undefined || v === null || v === '?' || v === '.' ? NaN : parseFloat(v));
  function looksLikeSfCif(text) { const h = text.slice(0, 400000); return /_refln\.index_h/i.test(h) && !/_atom_site\.cartn_x/i.test(h); }
  function cellMetric(c) { // reciprocal metric G* for s² = h G* h
    const R = Math.PI / 180, [a, b, cc] = c, ca = Math.cos(c[3] * R), cb = Math.cos(c[4] * R), cg = Math.cos(c[5] * R);
    const g = [[a * a, a * b * cg, a * cc * cb], [a * b * cg, b * b, b * cc * ca], [a * cc * cb, b * cc * ca, cc * cc]];
    const det = g[0][0] * (g[1][1] * g[2][2] - g[1][2] * g[2][1]) - g[0][1] * (g[1][0] * g[2][2] - g[1][2] * g[2][0]) + g[0][2] * (g[1][0] * g[2][1] - g[1][1] * g[2][0]);
    const inv = [[(g[1][1] * g[2][2] - g[1][2] * g[2][1]) / det, (g[0][2] * g[2][1] - g[0][1] * g[2][2]) / det, (g[0][1] * g[1][2] - g[0][2] * g[1][1]) / det],
      [(g[1][2] * g[2][0] - g[1][0] * g[2][2]) / det, (g[0][0] * g[2][2] - g[0][2] * g[2][0]) / det, (g[0][2] * g[1][0] - g[0][0] * g[1][2]) / det],
      [(g[1][0] * g[2][1] - g[1][1] * g[2][0]) / det, (g[0][1] * g[2][0] - g[0][0] * g[2][1]) / det, (g[0][0] * g[1][1] - g[0][1] * g[1][0]) / det]];
    return (h, k, l) => h * h * inv[0][0] + k * k * inv[1][1] + l * l * inv[2][2] + 2 * (h * k * inv[0][1] + h * l * inv[0][2] + k * l * inv[1][2]);
  }
  /* French & Wilson (1978), acentric prior: E[√J | I, σ] with p(J) ∝ exp(−J/Σ) and a Gaussian likelihood, Σ the mean
   * intensity of the resolution shell. Evaluated on a grid around the observation. */
  function frenchWilson(I, S, s2) {
    const n = I.length, NB = 20, F = new Float32Array(n), SF = new Float32Array(n);
    let mx = 0; for (let i = 0; i < n; i++) if (isFinite(I[i]) && s2[i] > mx) mx = s2[i];
    const sum = new Float64Array(NB), cnt = new Float64Array(NB), bin = (v) => Math.min(NB - 1, Math.floor((v / (mx || 1)) ** 1.5 * NB));
    for (let i = 0; i < n; i++) if (isFinite(I[i])) { const b = bin(s2[i]); sum[b] += I[i]; cnt[b]++; }
    const mean = Array.from(sum, (v, b) => Math.max(cnt[b] ? v / cnt[b] : 1, 1e-6));
    for (let i = 0; i < n; i++) {
      if (!isFinite(I[i])) { F[i] = NaN; SF[i] = NaN; continue; }
      const sig = S[i] > 0 ? S[i] : Math.max(Math.abs(I[i]) * 0.05, 1e-3), Sg = mean[bin(s2[i])];
      if (I[i] > 6 * sig) { F[i] = Math.sqrt(I[i]); SF[i] = sig / (2 * F[i]); continue; }
      const lo = Math.max(0, I[i] - 8 * sig), hi = Math.max(I[i] + 8 * sig, 10 * sig), N = 64, dJ = (hi - lo) / N;
      let w0 = 0, w1 = 0, w2 = 0;
      for (let q = 0; q <= N; q++) { const J = lo + q * dJ, z = (I[i] - J) / sig, w = Math.exp(-0.5 * z * z - J / Sg); w0 += w; w1 += w * Math.sqrt(J); w2 += w * J; }
      const m = w1 / w0; F[i] = m; SF[i] = Math.sqrt(Math.max(w2 / w0 - m * m, 0));
    }
    return { F, SF };
  }
  // ---------------------------------------------------------------- MTZ writer
  function writeMtz({ cell, sg, columns, title, wavelength }) {
    const ncol = columns.length, nref = columns[0].data.length, recs = [], pad = (s) => (s + ' '.repeat(80)).slice(0, 80);
    const ops = sg[6], name = sg[2], lat = name.trim()[0], nCen = { P: 1, A: 2, B: 2, C: 2, I: 2, F: 4, R: 1, H: 3 }[lat] || 1;
    recs.push(pad('VERS MTZ:V1.1'), pad('TITLE ' + title), pad(`NCOL ${String(ncol).padStart(8)} ${String(nref).padStart(12)} ${String(0).padStart(8)}`));
    recs.push(pad('CELL ' + cell.map((v) => v.toFixed(4).padStart(10)).join('')), pad('SORT    0   0   0   0   0'));
    recs.push(pad(`SYMINF ${String(ops.length).padStart(3)} ${String(ops.length / nCen).padStart(3)} ${lat} ${String(sg[4] || sg[0]).padStart(5)} '${name}' '${sg[5]}'`));
    for (const o of ops) recs.push(pad('SYMM ' + o.toUpperCase()));
    const s2f = cellMetric(cell); let lo = Infinity, hi = 0;
    for (let r = 0; r < nref; r++) { const s2 = s2f(columns[0].data[r], columns[1].data[r], columns[2].data[r]); if (s2 > 0) { lo = Math.min(lo, s2); hi = Math.max(hi, s2); } }
    recs.push(pad(`RESO ${lo.toFixed(6)} ${hi.toFixed(6)}`), pad('VALM NAN'));
    for (const c of columns) {
      let mn = Infinity, mx = -Infinity; for (const v of c.data) if (isFinite(v)) { if (v < mn) mn = v; if (v > mx) mx = v; }
      if (!isFinite(mn)) { mn = 0; mx = 0; }
      recs.push(pad(`COLUMN ${c.label.padEnd(30)} ${c.type} ${mn.toFixed(4).padStart(17)} ${mx.toFixed(4).padStart(17)} ${c.type === 'H' ? 0 : 1}`));
    }
    const cs = cell.map((v) => v.toFixed(4).padStart(10)).join('');
    recs.push(pad('NDIF        2'), pad('PROJECT       0 HKL_base'), pad('CRYSTAL       0 HKL_base'), pad('DATASET       0 HKL_base'), pad('DCELL         0 ' + cs), pad('DWAVEL        0    0.00000'));
    recs.push(pad('PROJECT       1 pdb'), pad('CRYSTAL       1 pdb'), pad('DATASET       1 pdb'), pad('DCELL         1 ' + cs), pad('DWAVEL        1 ' + (wavelength > 0 ? wavelength : 1).toFixed(5).padStart(10)));
    recs.push(pad('END'), pad('MTZENDOFHEADERS'));
    const dataBytes = ncol * nref * 4, buf = new ArrayBuffer(80 + dataBytes + recs.length * 80), dv = new DataView(buf), u8 = new Uint8Array(buf);
    'MTZ '.split('').forEach((ch, i) => { u8[i] = ch.charCodeAt(0); });
    dv.setInt32(4, (80 + dataBytes) / 4 + 1, true); u8[8] = 0x44; u8[9] = 0x41;
    let o = 80;
    for (let r = 0; r < nref; r++) for (let c = 0; c < ncol; c++) { dv.setFloat32(o, columns[c].data[r], true); o += 4; }
    for (const rec of recs) { for (let i = 0; i < 80; i++) u8[o + i] = rec.charCodeAt(i) & 0xff; o += 80; }
    return buf;
  }
  // ---------------------------------------------------------------- sf-cif → MTZ
  function toMtz(text, fileName) {
    const bl = blocks(text); let B = null, nData = 0;
    const parsed = bl.map((b) => parseBlock(tokens(text, b.start, b.end)));
    const hasData = (p) => p.get('_refln.index_h') && ['_refln.f_meas_au', '_refln.f_meas', '_refln.intensity_meas', '_refln.f_squared_meas', '_refln.pdbx_f_plus', '_refln.pdbx_i_plus'].some((n) => p.get(n));
    parsed.forEach((p) => { if (hasData(p)) { nData++; if (!B) B = p; } });
    if (!B) B = parsed.find((p) => p.get('_refln.index_h') && p.get('_refln.pdbx_fwt'));
    if (!B) throw new Error('no reflection loop (_refln) with amplitudes, intensities or map coefficients');
    const pick = (n) => B.val(n) !== undefined ? B.val(n) : (parsed.find((p) => p.val(n) !== undefined) || { val: () => undefined }).val(n);
    const cell = ['length_a', 'length_b', 'length_c', 'angle_alpha', 'angle_beta', 'angle_gamma'].map((k, i) => { const v = num(pick('_cell.' + k)); return isFinite(v) ? v : i < 3 ? NaN : 90; });
    if (!cell.slice(0, 3).every((v) => v > 0)) throw new Error('no unit cell (_cell) in the file');
    const sgName = pick('_symmetry.space_group_name_h-m') || pick('_space_group.name_h-m_alt') || pick('_space_group.name_h-m_full');
    const sgNum = num(pick('_symmetry.int_tables_number') || pick('_space_group.it_number'));
    let sg = findSG(sgName, sgNum), sgNote = '';
    if (!sg) {
      const xyz = B.get('_symmetry_equiv.pos_as_xyz') || B.get('_space_group_symop.operation_xyz');
      if (xyz && xyz.length) { sg = [sgNum || 0, sgName || 'P 1', sgName || 'P 1', '', sgNum || 0, 'PG1', xyz.map((s) => s.toLowerCase().replace(/\s/g, ''))]; sgNote = ' (operators from the file)'; }
      else if (!sgName || /^p\s*1$/i.test(sgName)) sg = SG[0];
      else throw new Error(`space group "${sgName}" is not a protein (Sohncke) space group and the file lists no operators`);
    }
    const col = (n) => B.get('_refln.' + n);
    const H = col('index_h'), K = col('index_k'), L = col('index_l'), n = H.length;
    const status = col('status'), rff = col('pdbx_r_free_flag');
    const arr = (c) => { if (!c) return null; const f = new Float32Array(n); for (let i = 0; i < n; i++) f[i] = num(c[i]); return f; };
    const Fm = arr(col('f_meas_au') || col('f_meas')), Fs = arr(col('f_meas_sigma_au') || col('f_meas_sigma'));
    const Im = arr(col('intensity_meas') || col('f_squared_meas')), Is = arr(col('intensity_sigma') || col('f_squared_sigma'));
    const Fp = arr(col('pdbx_f_plus')), Fps = arr(col('pdbx_f_plus_sigma')), Fn = arr(col('pdbx_f_minus')), Fns = arr(col('pdbx_f_minus_sigma'));
    const Ip = arr(col('pdbx_i_plus')), Ips = arr(col('pdbx_i_plus_sigma')), In = arr(col('pdbx_i_minus')), Ins = arr(col('pdbx_i_minus_sigma'));
    const FWT = arr(col('pdbx_fwt')), PHWT = arr(col('pdbx_phwt')), DF = arr(col('pdbx_delfwt')), DP = arr(col('pdbx_delphwt') || col('pdbx_phdelwt'));
    // free set: status 'f' (mmCIF standard), else pdbx_r_free_flag (0 = free when it runs 0…N as in CCP4, the rarer value when 0/1)
    let freeOf = null, freeHow = '';
    if (status && status.some((s) => s === 'f')) { freeOf = (i) => status[i] === 'f'; freeHow = "status 'f'"; }
    else if (rff) {
      const cnt = {}; rff.forEach((v) => { if (v !== '?' && v !== '.') cnt[v] = (cnt[v] || 0) + 1; });
      const keys = Object.keys(cnt);
      if (keys.length > 2 && cnt['0']) { freeOf = (i) => rff[i] === '0'; freeHow = 'pdbx_r_free_flag = 0'; }
      else if (keys.length === 2) { const fv = keys.sort((a, b) => cnt[a] - cnt[b])[0]; freeOf = (i) => rff[i] === fv; freeHow = `pdbx_r_free_flag = ${fv}`; }
    }
    const keep = []; const s2f = cellMetric(cell);
    for (let i = 0; i < n; i++) {
      const st = status ? status[i] : 'o';
      if (st === 'x' || st === '-' || st === '<') { if (!(FWT && isFinite(FWT[i]))) continue; }
      const h = +H[i], k = +K[i], l = +L[i]; if (!h && !k && !l) continue;
      keep.push(i);
    }
    const m = keep.length, take = (a) => { const f = new Float32Array(m); for (let q = 0; q < m; q++) f[q] = a[keep[q]]; return f; };
    const obsOK = (i) => !status || (status[i] !== 'x' && status[i] !== '-' && status[i] !== '<');
    const cols = [{ label: 'H', type: 'H', data: Float32Array.from(keep, (i) => +H[i]) }, { label: 'K', type: 'H', data: Float32Array.from(keep, (i) => +K[i]) }, { label: 'L', type: 'H', data: Float32Array.from(keep, (i) => +L[i]) }];
    if (freeOf) cols.push({ label: 'FreeR_flag', type: 'I', data: Float32Array.from(keep, (i) => (freeOf(i) ? 0 : 1 + ((((+H[i]) * 7 + (+K[i]) * 13 + (+L[i]) * 17) % 19) + 19) % 19)) });
    const notes = []; let fSource = null;
    const masked = (a) => { const f = take(a); for (let q = 0; q < m; q++) if (!obsOK(keep[q])) f[q] = NaN; return f; };
    let Fcol = null, SFcol = null;
    if (Fm) { Fcol = masked(Fm); SFcol = Fs ? masked(Fs) : new Float32Array(m).fill(NaN); fSource = 'F_meas'; }
    else if (Fp || Fn) {
      Fcol = new Float32Array(m); SFcol = new Float32Array(m);
      for (let q = 0; q < m; q++) { const i = keep[q], a = Fp ? Fp[i] : NaN, b = Fn ? Fn[i] : NaN, sa = Fps ? Fps[i] : NaN, sb = Fns ? Fns[i] : NaN;
        if (isFinite(a) && isFinite(b)) { Fcol[q] = (a + b) / 2; SFcol[q] = 0.5 * Math.hypot(sa || 0, sb || 0); } else if (isFinite(a)) { Fcol[q] = a; SFcol[q] = sa; } else { Fcol[q] = b; SFcol[q] = sb; } }
      fSource = 'mean of F(+)/F(−)';
    }
    let Icol = null, SIcol = null;
    if (Im) { Icol = masked(Im); SIcol = Is ? masked(Is) : new Float32Array(m).fill(NaN); }
    else if (Ip || In) {
      Icol = new Float32Array(m); SIcol = new Float32Array(m);
      for (let q = 0; q < m; q++) { const i = keep[q], a = Ip ? Ip[i] : NaN, b = In ? In[i] : NaN, sa = Ips ? Ips[i] : NaN, sb = Ins ? Ins[i] : NaN;
        if (isFinite(a) && isFinite(b)) { Icol[q] = (a + b) / 2; SIcol[q] = 0.5 * Math.hypot(sa || 0, sb || 0); } else if (isFinite(a)) { Icol[q] = a; SIcol[q] = sa; } else { Icol[q] = b; SIcol[q] = sb; } }
    }
    if (!Fcol && Icol) {
      const s2 = Float32Array.from(keep, (i) => s2f(+H[i], +K[i], +L[i]));
      const fw = frenchWilson(Icol, SIcol, s2); Fcol = fw.F; SFcol = fw.SF; fSource = 'intensities (French–Wilson)';
    }
    if (Fcol) cols.push({ label: 'F', type: 'F', data: Fcol }, { label: 'SIGF', type: 'Q', data: SFcol });
    if (Icol) cols.push({ label: 'IMEAN', type: 'J', data: Icol }, { label: 'SIGIMEAN', type: 'Q', data: SIcol });
    if (Fp && Fn) cols.push({ label: 'F(+)', type: 'G', data: masked(Fp) }, { label: 'SIGF(+)', type: 'L', data: Fps ? masked(Fps) : new Float32Array(m).fill(NaN) }, { label: 'F(-)', type: 'G', data: masked(Fn) }, { label: 'SIGF(-)', type: 'L', data: Fns ? masked(Fns) : new Float32Array(m).fill(NaN) });
    if (Ip && In) cols.push({ label: 'I(+)', type: 'K', data: masked(Ip) }, { label: 'SIGI(+)', type: 'M', data: Ips ? masked(Ips) : new Float32Array(m).fill(NaN) }, { label: 'I(-)', type: 'K', data: masked(In) }, { label: 'SIGI(-)', type: 'M', data: Ins ? masked(Ins) : new Float32Array(m).fill(NaN) });
    if (FWT && PHWT) cols.push({ label: 'FWT', type: 'F', data: take(FWT) }, { label: 'PHWT', type: 'P', data: take(PHWT) });
    if (DF && DP) cols.push({ label: 'DELFWT', type: 'F', data: take(DF) }, { label: 'PHDELWT', type: 'P', data: take(DP) });
    let nObs = 0, dmin = Infinity, dmax = 0;
    if (Fcol) for (let q = 0; q < m; q++) if (isFinite(Fcol[q])) { nObs++; const s2 = s2f(cols[0].data[q], cols[1].data[q], cols[2].data[q]); const d = 1 / Math.sqrt(s2); if (d < dmin) dmin = d; if (d > dmax) dmax = d; }
    const wl = num(pick('_diffrn_radiation_wavelength.wavelength'));
    const base = String(fileName || 'data').replace(/\.(gz)$/i, '').replace(/\.(cif|mmcif|ent)$/i, '');
    const buffer = writeMtz({ cell, sg, columns: cols, title: 'from ' + (fileName || 'sf.cif') + ' (Sextant sf-cif reader)', wavelength: wl });
    notes.push(`${fileName || 'sf.cif'}: PDB structure-factor file, ${nObs} observed reflections${isFinite(dmin) ? ` (${dmax.toFixed(1)}–${dmin.toFixed(2)} Å)` : ''}, ${sg[2]}${sgNote}, cell ${cell.map((v, i) => v.toFixed(i < 3 ? 2 : 1)).join(' ')}`);
    if (fSource) notes.push('amplitudes from ' + fSource);
    notes.push(freeOf ? `free set from ${freeHow} (${Array.from(keep).filter((i) => freeOf(i)).length} reflections, FreeR_flag = 0)` : 'no free set in the file');
    if (nData > 1) notes.push(`${nData} data blocks with measured data; the first was read`);
    return { buffer, name: base + '.mtz', note: notes.join('; '), columns: cols.map((c) => c.label), nObs, dmin, cell, spaceGroup: sg[2] };
  }
  /* For a dropped / chosen file: returns { buffer, name, note } — the MTZ itself for .mtz input, the converted data for an
   * sf-cif (also gzipped), or null when the file is neither. `gunzip(u8)` may be passed for .gz files. */
  async function fileToMtz(file, gunzip) {
    let u8 = new Uint8Array(await file.arrayBuffer()); let name = file.name;
    if (u8[0] === 0x1f && u8[1] === 0x8b) {
      if (gunzip) u8 = await gunzip(u8);
      else if (typeof DecompressionStream !== 'undefined') u8 = new Uint8Array(await new Response(new Blob([u8]).stream().pipeThrough(new DecompressionStream('gzip'))).arrayBuffer());
      name = name.replace(/\.gz$/i, '');
    }
    if (u8[0] === 0x4d && u8[1] === 0x54 && u8[2] === 0x5a) return { buffer: u8.buffer.slice(u8.byteOffset, u8.byteOffset + u8.byteLength), name, note: null };
    const text = new TextDecoder('latin1').decode(u8);
    if (!looksLikeSfCif(text)) return null;
    return toMtz(text, name);
  }
  const isSfCifName = (n) => /(-sf|_sf|sf)\.(cif|mmcif|ent)(\.gz)?$/i.test(n) || /\.(cif|mmcif)(\.gz)?$/i.test(n);
  G.SFCIF = { toMtz, fileToMtz, looksLikeSfCif, isSfCifName, findSG, writeMtz, frenchWilson, VERSION: '1.0' };
})(typeof window !== 'undefined' ? window : globalThis);
/* Helpers used by the Sextant programs at their data inputs. */
(function (G) {
  'use strict';
  const S = G.SFCIF;
  // ArrayBuffer + file name → { buffer, name, note } when the bytes are an sf-cif, else null
  S.convert = function (buf, name) {
    const u8 = new Uint8Array(buf);
    if (u8.length < 16 || (u8[0] === 0x4d && u8[1] === 0x54 && u8[2] === 0x5a)) return null;
    if (!/\.(cif|mmcif|ent|txt)$/i.test(name) && !/^(data_|#)/.test(new TextDecoder('latin1').decode(u8.subarray(0, 8)))) return null;
    const head = new TextDecoder('latin1').decode(u8.subarray(0, Math.min(u8.length, 400000)));
    if (!S.looksLikeSfCif(head)) return null;
    return S.toMtz(new TextDecoder('latin1').decode(u8), name);
  };
  // File list → the same list with every sf-cif replaced by a File holding the converted MTZ (name <base>.mtz)
  S.replaceInList = async function (files, log) {
    const out = [];
    for (const f of files) {
      if (!/\.(cif|mmcif)(\.gz)?$/i.test(f.name) || /\.gz$/i.test(f.name)) { out.push(f); continue; }
      try {
        const head = new TextDecoder('latin1').decode(new Uint8Array(await f.slice(0, 400000).arrayBuffer()));
        if (!S.looksLikeSfCif(head)) { out.push(f); continue; }
        const r = S.toMtz(new TextDecoder('latin1').decode(new Uint8Array(await f.arrayBuffer())), f.name);
        const nf = new File([r.buffer], r.name, { type: 'application/octet-stream' });
        try { Object.defineProperty(nf, 'webkitRelativePath', { value: (f.webkitRelativePath || f.name).replace(/[^/]+$/, r.name) }); } catch (e) { /* read-only in some browsers */ }
        nf.sfcifNote = r.note; nf.sfcifSource = f.name;
        if (log) log(r.note);
        out.push(nf);
      } catch (e) { if (log) log(`${f.name}: not read as structure factors (${e.message})`); out.push(f); }
    }
    return out;
  };
})(typeof window !== 'undefined' ? window : globalThis);


;
/* Sextant MR — núcleo de substituição molecular (molecular replacement)
 * Echo Life Sciences — roda no navegador; cálculos pesados em WebGPU com fallback em CPU.
 *
 * Abordagem (resumo):
 *  - Dados normalizados em E² (bins de resolução, fator epsilon).
 *  - Peso por reflexão w = D², D = exp(-(2π²/3)·rms²·s²) (rms estimado da identidade, Chothia-Lesk).
 *  - Função de rotação: correlação ponderada entre E²obs e Σ_k |Fm(Rᵀ·Mᵀ·Skᵀ·h)|² (soma incoerente
 *    sobre operadores), com |Fm|² pré-calculado numa grade recíproca cartesiana e interpolado.
 *    Amostragem uniforme de SO(3) por espirais super-Fibonacci.
 *  - Função de translação: CC exato (força bruta) entre |F(t)|²/ε e E²obs numa grade da cela,
 *    incluindo a contribuição de cópias já posicionadas.
 *  - Checagem de empacotamento (CA–CA) e refinamento de corpo rígido por busca em padrão.
 */
(function (root) {
'use strict';
const MR_VERSION = '0.1.4.0'; // bump on every change
const TAU = Math.PI * 2;
const D2R = Math.PI / 180;

// ------------------------------------------------------------------ álgebra 3x3 (row-major)
const M3 = {
  I() { return [1, 0, 0, 0, 1, 0, 0, 0, 1]; },
  mul(A, B) {
    const C = new Array(9);
    for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++)
      C[i * 3 + j] = A[i * 3] * B[j] + A[i * 3 + 1] * B[3 + j] + A[i * 3 + 2] * B[6 + j];
    return C;
  },
  vec(A, v) {
    return [A[0] * v[0] + A[1] * v[1] + A[2] * v[2],
            A[3] * v[0] + A[4] * v[1] + A[5] * v[2],
            A[6] * v[0] + A[7] * v[1] + A[8] * v[2]];
  },
  T(A) { return [A[0], A[3], A[6], A[1], A[4], A[7], A[2], A[5], A[8]]; },
  det(A) {
    return A[0] * (A[4] * A[8] - A[5] * A[7]) - A[1] * (A[3] * A[8] - A[5] * A[6]) + A[2] * (A[3] * A[7] - A[4] * A[6]);
  },
  inv(A) {
    const d = M3.det(A);
    return [
      (A[4] * A[8] - A[5] * A[7]) / d, (A[2] * A[7] - A[1] * A[8]) / d, (A[1] * A[5] - A[2] * A[4]) / d,
      (A[5] * A[6] - A[3] * A[8]) / d, (A[0] * A[8] - A[2] * A[6]) / d, (A[2] * A[3] - A[0] * A[5]) / d,
      (A[3] * A[7] - A[4] * A[6]) / d, (A[1] * A[6] - A[0] * A[7]) / d, (A[0] * A[4] - A[1] * A[3]) / d];
  },
};

function quatToMat(q) { // q = [w,x,y,z]
  const [w, x, y, z] = q;
  return [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y),
          2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x),
          2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)];
}
function matToQuat(R) {
  const tr = R[0] + R[4] + R[8];
  let w, x, y, z;
  if (tr > 0) {
    const s = Math.sqrt(tr + 1) * 2; w = 0.25 * s;
    x = (R[7] - R[5]) / s; y = (R[2] - R[6]) / s; z = (R[3] - R[1]) / s;
  } else if (R[0] > R[4] && R[0] > R[8]) {
    const s = Math.sqrt(1 + R[0] - R[4] - R[8]) * 2;
    w = (R[7] - R[5]) / s; x = 0.25 * s; y = (R[1] + R[3]) / s; z = (R[2] + R[6]) / s;
  } else if (R[4] > R[8]) {
    const s = Math.sqrt(1 + R[4] - R[0] - R[8]) * 2;
    w = (R[2] - R[6]) / s; x = (R[1] + R[3]) / s; y = 0.25 * s; z = (R[5] + R[7]) / s;
  } else {
    const s = Math.sqrt(1 + R[8] - R[0] - R[4]) * 2;
    w = (R[3] - R[1]) / s; x = (R[2] + R[6]) / s; y = (R[5] + R[7]) / s; z = 0.25 * s;
  }
  const n = Math.hypot(w, x, y, z);
  return [w / n, x / n, y / n, z / n];
}
function rotAngle(R1, R2) { // ângulo de R1ᵀR2 (graus)
  let tr = 0; for (let i = 0; i < 9; i++) tr += R1[i] * R2[i];
  return Math.acos(Math.max(-1, Math.min(1, (tr - 1) / 2))) / D2R;
}
function axisRot(axis, deg) {
  const c = Math.cos(deg * D2R), s = Math.sin(deg * D2R);
  if (axis === 0) return [1, 0, 0, 0, c, -s, 0, s, c];
  if (axis === 1) return [c, 0, s, 0, 1, 0, -s, 0, c];
  return [c, -s, 0, s, c, 0, 0, 0, 1];
}
function matToEulerZYZ(R) { // convenção cristalográfica (α, β, γ) em graus
  const b = Math.acos(Math.max(-1, Math.min(1, R[8])));
  let a, g;
  if (Math.abs(Math.sin(b)) > 1e-6) { a = Math.atan2(R[5], R[2]); g = Math.atan2(R[7], -R[6]); }
  else { a = Math.atan2(R[3], R[0]); g = 0; }
  const f = (x) => ((x / D2R) % 360 + 360) % 360;
  return [f(a), b / D2R, f(g)];
}
function randomQuat(rng) {
  const u1 = rng(), u2 = rng(), u3 = rng();
  const a = Math.sqrt(1 - u1), b = Math.sqrt(u1);
  return [a * Math.sin(TAU * u2), a * Math.cos(TAU * u2), b * Math.sin(TAU * u3), b * Math.cos(TAU * u3)];
}
function mulberry32(seed) {
  let t = seed >>> 0;
  return function () {
    t += 0x6D2B79F5; let r = Math.imul(t ^ (t >>> 15), 1 | t);
    r ^= r + Math.imul(r ^ (r >>> 7), 61 | r);
    return ((r ^ (r >>> 14)) >>> 0) / 4294967296;
  };
}
function gauss(rng) { return Math.sqrt(-2 * Math.log(rng() + 1e-12)) * Math.cos(TAU * rng()); }

// ------------------------------------------------------------------ cela e simetria
function makeCell(p) {
  const [a, b, c, al, be, ga] = p.map(Number);
  const ca = Math.cos(al * D2R), cb = Math.cos(be * D2R), cg = Math.cos(ga * D2R), sg = Math.sin(ga * D2R);
  const volume = a * b * c * Math.sqrt(1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg);
  const O = [a, b * cg, c * cb, 0, b * sg, c * (ca - cb * cg) / sg, 0, 0, volume / (a * b * sg)];
  return { params: [a, b, c, al, be, ga], O, M: M3.inv(O), volume };
}

function parseFrac(s) {
  if (s === '' || s === undefined) return 1;
  if (s.includes('/')) { const [n, d] = s.split('/'); return Number(n) / Number(d); }
  return Number(s);
}
function parseSymop(str) {
  const parts = str.toUpperCase().replace(/\s+/g, '').split(',');
  if (parts.length !== 3) throw new Error('Invalid symmetry operator: ' + str);
  const R = [0, 0, 0, 0, 0, 0, 0, 0, 0], t = [0, 0, 0];
  for (let i = 0; i < 3; i++) {
    const terms = parts[i].match(/[+-]?[^+-]+/g) || [];
    for (let term of terms) {
      let sign = 1;
      if (term[0] === '+') term = term.slice(1); else if (term[0] === '-') { sign = -1; term = term.slice(1); }
      const m = term.match(/^(.*?)\*?([XYZ])$/) || term.match(/^([XYZ])\*?(.*)$/);
      if (m && /[XYZ]/.test(term)) {
        const axisChar = /[XYZ]/.exec(term)[0];
        const coef = term.replace(axisChar, '').replace('*', '');
        R[i * 3 + 'XYZ'.indexOf(axisChar)] += sign * parseFrac(coef);
      } else {
        t[i] += sign * parseFrac(term);
      }
    }
  }
  return { R, t, text: str };
}

function symmetryInfo(ops, cell) {
  // rotações únicas (para a função de rotação) e versões cartesianas O·S·M
  const uniq = [];
  for (const op of ops) {
    if (!uniq.some((u) => u.R.every((v, i) => Math.abs(v - op.R[i]) < 1e-6))) uniq.push(op);
  }
  const cart = uniq.map((op) => M3.mul(M3.mul(cell.O, op.R), cell.M));
  return { ops, uniq, cart, nOps: ops.length, nCentering: ops.length / uniq.length };
}

// ------------------------------------------------------------------ MTZ
function parseMTZ(buf) {
  const u8 = new Uint8Array(buf);
  const dv = new DataView(buf);
  const magic = String.fromCharCode(u8[0], u8[1], u8[2], u8[3]);
  if (magic !== 'MTZ ') throw new Error('This file does not look like an MTZ (missing MTZ signature).');
  let le = (u8[8] >> 4) !== 1;
  const tryPtr = (little) => {
    let p = dv.getInt32(4, little);
    if (p === -1) p = Number(dv.getBigInt64(12, little));
    const off = (p - 1) * 4;
    return off >= 80 && off < buf.byteLength ? off : -1;
  };
  let hstart = tryPtr(le);
  if (hstart < 0) { le = !le; hstart = tryPtr(le); }
  if (hstart < 0) throw new Error('MTZ header not found.');
  let text = '';
  for (let i = hstart; i < u8.length; i++) text += String.fromCharCode(u8[i]);
  const out = { columns: [], symops: [], cell: null, dcells: {}, datasets: {}, spgName: '', spgNumber: 0, title: '', valm: NaN, ncol: 0, nref: 0, wavelength: null };
  for (let o = 0; o + 3 <= text.length; o += 80) {
    const rec = text.substr(o, 80);
    const key = rec.slice(0, 4).toUpperCase();
    const rest = rec.replace(/^\s*\S+/, '').trim();
    if (key === 'END ' || rec.trim() === 'END') break;
    if (key === 'NCOL') { const f = rest.split(/\s+/).map(Number); out.ncol = f[0]; out.nref = f[1]; }
    else if (key === 'CELL') out.cell = rest.split(/\s+/).slice(0, 6).map(Number);
    else if (key === 'DCEL') { const f = rest.split(/\s+/); out.dcells[f[0]] = f.slice(1, 7).map(Number); }
    else if (key === 'DATA') { const f = rest.split(/\s+/); (out.datasets[f[0]] = out.datasets[f[0]] || {}).name = f.slice(1).join(' '); }
    else if (key === 'DWAV') { const f = rest.split(/\s+/); (out.datasets[f[0]] = out.datasets[f[0]] || {}).wavelength = Number(f[1]); }
    else if (key === 'SYMM') out.symops.push(parseSymop(rest));
    else if (key === 'SYMI') {
      out.syminf = rec.trimEnd();
      const q = rest.match(/'([^']*)'/); if (q) out.spgName = q[1].trim();
      const f = rest.split(/\s+/); out.spgNumber = Number(f[3]) || 0;
    }
    else if (key === 'VALM') { const v = rest.split(/\s+/)[0]; out.valm = v.toUpperCase() === 'NAN' ? NaN : Number(v); }
    else if (key === 'TITL') out.title = rec.slice(5).trim();
    else if (key === 'COLU') {
      const f = rest.split(/\s+/);
      out.columns.push({ label: f[0], type: f[1], min: Number(f[2]), max: Number(f[3]), dataset: f[4] || '0' });
    }
  }
  // the real X-ray wavelength, when the file records one (placeholder datasets such as HKL_base are skipped)
  { const w = Object.values(out.datasets).find((d) => d.wavelength > 0.3 && d.wavelength < 5 && !/^(echo|HKL_base)$/i.test(d.name || '')); out.wavelength = w ? w.wavelength : null; }
  if (!out.cell) { const k = Object.keys(out.dcells).find((k) => out.dcells[k][0] > 0); if (k) out.cell = out.dcells[k]; }
  if (!out.cell) throw new Error('No unit cell found in the MTZ.');
  if (!out.symops.length) throw new Error('No symmetry operators (SYMM records) found in the MTZ.');
  const { ncol, nref } = out;
  const data = new Float32Array(ncol * nref);
  for (let i = 0; i < ncol * nref; i++) data[i] = dv.getFloat32(80 + 4 * i, le);
  if (!isNaN(out.valm)) for (let i = 0; i < data.length; i++) if (data[i] === out.valm) data[i] = NaN;
  out.data = data;
  return out;
}

function mtzColumnChoices(mtz) {
  const cols = mtz.columns, res = [];
  for (let i = 0; i < cols.length; i++) {
    const t = cols[i].type;
    if (t !== 'J' && t !== 'F') continue;
    let sig = -1;
    if (i + 1 < cols.length && cols[i + 1].type === 'Q') sig = i + 1;
    res.push({ index: i, sigIndex: sig, label: cols[i].label, sigLabel: sig >= 0 ? cols[sig].label : '', intensity: t === 'J' });
  }
  res.sort((a, b) => (b.intensity - a.intensity));
  return res;
}

function mtzToData(mtz, choice) {
  const ih = mtz.columns.findIndex((c) => c.type === 'H');
  if (ih < 0) throw new Error('H K L columns not found.');
  const n = mtz.nref, nc = mtz.ncol;
  const hkl = new Int32Array(n * 3), I = new Float32Array(n), sig = new Float32Array(n);
  let m = 0;
  for (let r = 0; r < n; r++) {
    const v = mtz.data[r * nc + choice.index];
    if (!isFinite(v)) continue;
    hkl[m * 3] = Math.round(mtz.data[r * nc + ih]);
    hkl[m * 3 + 1] = Math.round(mtz.data[r * nc + ih + 1]);
    hkl[m * 3 + 2] = Math.round(mtz.data[r * nc + ih + 2]);
    const s = choice.sigIndex >= 0 ? mtz.data[r * nc + choice.sigIndex] : 0;
    if (choice.intensity) { I[m] = v; sig[m] = s; } else { I[m] = v * v; sig[m] = 2 * Math.abs(v) * (s || 0); }
    m++;
  }
  return {
    cell: makeCell(mtz.cell), ops: mtz.symops, spgName: mtz.spgName || 'P 1',
    hkl: hkl.subarray(0, m * 3), I: I.subarray(0, m), sig: sig.subarray(0, m), n: m,
    source: choice.label,
  };
}

// space-group number and point group for SYMINF when the input MTZ has none (common protein space groups)
const SPG_INFO = {
  'P 1': [1, 'PG1'], 'P 1 2 1': [3, 'PG2'], 'P 1 21 1': [4, 'PG2'], 'C 1 2 1': [5, 'PG2'], 'P 2 2 2': [16, 'PG222'], 'P 2 2 21': [17, 'PG222'],
  'P 21 21 2': [18, 'PG222'], 'P 21 21 21': [19, 'PG222'], 'C 2 2 21': [20, 'PG222'], 'C 2 2 2': [21, 'PG222'], 'F 2 2 2': [22, 'PG222'],
  'I 2 2 2': [23, 'PG222'], 'I 21 21 21': [24, 'PG222'], 'P 4': [75, 'PG4'], 'P 41': [76, 'PG4'], 'P 42': [77, 'PG4'], 'P 43': [78, 'PG4'],
  'I 4': [79, 'PG4'], 'I 41': [80, 'PG4'], 'P 4 2 2': [89, 'PG422'], 'P 4 21 2': [90, 'PG422'], 'P 41 2 2': [91, 'PG422'], 'P 41 21 2': [92, 'PG422'],
  'P 42 2 2': [93, 'PG422'], 'P 42 21 2': [94, 'PG422'], 'P 43 2 2': [95, 'PG422'], 'P 43 21 2': [96, 'PG422'], 'I 4 2 2': [97, 'PG422'],
  'I 41 2 2': [98, 'PG422'], 'P 3': [143, 'PG3'], 'P 31': [144, 'PG3'], 'P 32': [145, 'PG3'], 'R 3': [146, 'PG3'], 'H 3': [146, 'PG3'],
  'P 3 1 2': [149, 'PG312'], 'P 3 2 1': [150, 'PG321'], 'P 31 1 2': [151, 'PG312'], 'P 31 2 1': [152, 'PG321'], 'P 32 1 2': [153, 'PG312'],
  'P 32 2 1': [154, 'PG321'], 'R 3 2': [155, 'PG32'], 'H 3 2': [155, 'PG32'], 'P 6': [168, 'PG6'], 'P 61': [169, 'PG6'], 'P 65': [170, 'PG6'],
  'P 62': [171, 'PG6'], 'P 64': [172, 'PG6'], 'P 63': [173, 'PG6'], 'P 6 2 2': [177, 'PG622'], 'P 61 2 2': [178, 'PG622'], 'P 65 2 2': [179, 'PG622'],
  'P 62 2 2': [180, 'PG622'], 'P 64 2 2': [181, 'PG622'], 'P 63 2 2': [182, 'PG622'], 'P 2 3': [195, 'PG23'], 'F 2 3': [196, 'PG23'],
  'I 2 3': [197, 'PG23'], 'P 21 3': [198, 'PG23'], 'I 21 3': [199, 'PG23'], 'P 4 3 2': [207, 'PG432'], 'P 42 3 2': [208, 'PG432'],
  'F 4 3 2': [209, 'PG432'], 'F 41 3 2': [210, 'PG432'], 'I 4 3 2': [211, 'PG432'], 'P 43 3 2': [212, 'PG432'], 'P 41 3 2': [213, 'PG432'], 'I 41 3 2': [214, 'PG432'],
};
function writeMTZ({ cell, symops, spgName, spgNumber, columns, title, syminf, wavelength }) {
  symops = symops.map((op) => (typeof op === 'string' ? op : op.text));
  const ncol = columns.length, nref = columns[0].data.length;
  const recs = [];
  const pad = (s) => (s + ' '.repeat(80)).slice(0, 80);
  recs.push(pad('VERS MTZ:V1.1'));
  recs.push(pad('TITLE ' + (title || 'Sextant MR')));
  recs.push(pad(`NCOL ${String(ncol).padStart(8)} ${String(nref).padStart(12)} ${String(0).padStart(8)}`));
  recs.push(pad('CELL ' + cell.map((v) => v.toFixed(4).padStart(10)).join('')));
  recs.push(pad('SORT    0   0   0   0   0'));
  const lat = spgName.trim()[0];
  const known = SPG_INFO[spgName.replace(/\s+/g, ' ').trim()];
  if (!spgNumber && known) spgNumber = known[0];
  const nPrim = symops.length / ({ P: 1, A: 2, B: 2, C: 2, I: 2, F: 4, R: 3, H: 3 }[lat] || 1);
  const pg = known ? known[1] : 'PG1';
  recs.push(pad(syminf || `SYMINF ${String(symops.length).padStart(3)} ${String(nPrim).padStart(3)} ${lat} ${String(spgNumber || 0).padStart(5)} '${spgName}' '${pg}'`));
  for (const s of symops) recs.push(pad('SYMM ' + s.toUpperCase()));
  let dmin = 1e9, dmax = 0;
  const rc = makeCell(cell);
  const MT = M3.T(rc.M);
  for (let r = 0; r < nref; r++) {
    const q = M3.vec(MT, [columns[0].data[r], columns[1].data[r], columns[2].data[r]]);
    const s2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
    if (s2 > 0) { dmin = Math.min(dmin, s2); dmax = Math.max(dmax, s2); }
  }
  recs.push(pad(`RESO ${dmin.toFixed(6)} ${dmax.toFixed(6)}`));
  recs.push(pad('VALM NAN'));
  for (const c of columns) {
    let mn = Infinity, mx = -Infinity;
    for (const v of c.data) if (isFinite(v)) { mn = Math.min(mn, v); mx = Math.max(mx, v); }
    if (!isFinite(mn) || !isFinite(mx)) { mn = 0; mx = 0; }
    recs.push(pad(`COLUMN ${c.label.padEnd(30)} ${c.type} ${mn.toFixed(4).padStart(17)} ${mx.toFixed(4).padStart(17)} ${c.type === 'H' ? 0 : 1}`));
  }
  recs.push(pad('NDIF        2'));
  recs.push(pad('PROJECT       0 HKL_base'));
  recs.push(pad('CRYSTAL       0 HKL_base'));
  recs.push(pad('DATASET       0 HKL_base'));
  recs.push(pad('DCELL         0 ' + cell.map((v) => v.toFixed(4).padStart(10)).join('')));
  recs.push(pad('DWAVEL        0    0.00000'));
  // dataset 1 carries the input's wavelength when known; otherwise it is the placeholder 'echo' at 1.0 Å
  const ds1 = wavelength > 0 ? 'sextant' : 'echo';
  recs.push(pad('PROJECT       1 ' + ds1));
  recs.push(pad('CRYSTAL       1 ' + ds1));
  recs.push(pad('DATASET       1 ' + ds1));
  recs.push(pad('DCELL         1 ' + cell.map((v) => v.toFixed(4).padStart(10)).join('')));
  recs.push(pad('DWAVEL        1 ' + (wavelength > 0 ? wavelength : 1).toFixed(5).padStart(10)));
  recs.push(pad('END'));
  recs.push(pad('MTZENDOFHEADERS'));
  const dataBytes = ncol * nref * 4;
  const total = 80 + dataBytes + recs.length * 80;
  const buf = new ArrayBuffer(total);
  const dv = new DataView(buf), u8 = new Uint8Array(buf);
  'MTZ '.split('').forEach((ch, i) => (u8[i] = ch.charCodeAt(0)));
  dv.setInt32(4, (80 + dataBytes) / 4 + 1, true);
  u8[8] = 0x44; u8[9] = 0x41;
  let o = 80;
  for (let r = 0; r < nref; r++) for (let c = 0; c < ncol; c++) { dv.setFloat32(o, columns[c].data[r], true); o += 4; }
  for (const rec of recs) { for (let i = 0; i < 80; i++) u8[o + i] = rec.charCodeAt(i) & 0xff; o += 80; }
  return buf;
}

// ------------------------------------------------------------------ coordenadas (PDB / mmCIF)
const ELEMENT_Z = { H: 1, D: 1, C: 6, N: 7, O: 8, F: 9, NA: 11, MG: 12, P: 15, S: 16, CL: 17, K: 19, CA: 20, MN: 25, FE: 26, CO: 27, NI: 28, CU: 29, ZN: 30, SE: 34, BR: 35, I: 53 };
function guessElement(name, el) {
  if (el && el.trim()) return el.trim().toUpperCase();
  const n = name.trim().replace(/[0-9]/g, '');
  return (n[0] || 'C').toUpperCase();
}
function parseCompnd(text) { // COMPND MOL_ID/MOLECULE/CHAIN -> nome por cadeia
  const names = {};
  for (const block of text.split(/MOL_ID:/).slice(1)) {
    const mol = /MOLECULE:\s*([^;]*)/.exec(block), ch = /CHAIN:\s*([^;]*)/.exec(block);
    if (mol && ch) for (const c of ch[1].split(',').map((x) => x.trim()).filter(Boolean)) names[c] = mol[1].replace(/\s+/g, ' ').trim();
  }
  return names;
}
function parsePDB(text) {
  const atoms = []; let cryst = null; let compnd = '';
  for (const line of text.split(/\r?\n/)) {
    const rec = line.slice(0, 6);
    if (rec === 'COMPND') compnd += ' ' + line.slice(10).trimEnd();
    if (rec === 'CRYST1') cryst = { cell: [6, 15, 24, 33, 40, 47].map((s, i) => Number(line.slice(s, s + (i < 3 ? 9 : 7)))), spg: line.slice(55, 66).trim() };
    if (rec === 'ENDMDL') break;
    if (rec !== 'ATOM  ' && rec !== 'HETATM') continue;
    const name = line.slice(12, 16);
    atoms.push({
      het: rec === 'HETATM', serial: Number(line.slice(6, 11)), name: name.trim(), rawName: name,
      altLoc: line[16] || ' ', resName: line.slice(17, 20).trim(), chain: line[21] || 'A',
      resSeq: Number(line.slice(22, 26)), iCode: line[26] || ' ',
      x: Number(line.slice(30, 38)), y: Number(line.slice(38, 46)), z: Number(line.slice(46, 54)),
      occ: Number(line.slice(54, 60)) || 1, b: Number(line.slice(60, 66)) || 0,
      element: guessElement(name, line.slice(76, 78)),
    });
  }
  return { atoms, cryst, chainNames: parseCompnd(compnd) };
}
function cifTokens(line) {
  const out = []; let i = 0;
  while (i < line.length) {
    while (i < line.length && /\s/.test(line[i])) i++;
    if (i >= line.length) break;
    const q = line[i];
    if (q === "'" || q === '"') {
      let j = i + 1;
      while (j < line.length && !(line[j] === q && (j + 1 >= line.length || /\s/.test(line[j + 1])))) j++;
      out.push(line.slice(i + 1, j)); i = j + 1;
    } else { let j = i; while (j < line.length && !/\s/.test(line[j])) j++; out.push(line.slice(i, j)); i = j; }
  }
  return out;
}
function parseCIF(text) {
  const lines = text.split(/\r?\n/);
  const atoms = []; let cell = {};
  const entityDesc = {}; const chainEntity = {};
  for (let i = 0; i < lines.length; i++) {
    const l = lines[i].trim();
    // _entity (loop ou par chave-valor) -> descrição de cada entidade
    if (l === 'loop_' && i + 1 < lines.length && lines[i + 1].trim().startsWith('_entity.')) {
      const keys = []; let j = i + 1;
      while (j < lines.length && lines[j].trim().startsWith('_entity.')) { keys.push(lines[j].trim().slice(8).split(/\s/)[0]); j++; }
      const iId = keys.indexOf('id'), iD = keys.indexOf('pdbx_description');
      let buf = [];
      for (; j < lines.length; j++) {
        const t = lines[j].trim();
        if (!t || t === '#' || t.startsWith('loop_') || t.startsWith('_')) break;
        if (t.startsWith(';')) { buf.push(t.slice(1).trim() || ''); continue; }
        buf = buf.concat(cifTokens(t));
        while (buf.length >= keys.length) { const f = buf.splice(0, keys.length); if (iId >= 0 && iD >= 0) entityDesc[f[iId]] = f[iD]; }
      }
      i = j - 1; continue;
    }
    const em = l.match(/^_entity\.(id|pdbx_description)\s+(.+)$/);
    if (em) { const v = cifTokens(em[2])[0]; if (em[1] === 'id') entityDesc.__single = v; else entityDesc.__desc = v; }
    const cm = l.match(/^_cell\.(length_a|length_b|length_c|angle_alpha|angle_beta|angle_gamma)\s+(\S+)/);
    if (cm) cell[cm[1]] = Number(cm[2]);
    if (l === 'loop_' && i + 1 < lines.length && lines[i + 1].trim().startsWith('_atom_site.')) {
      const keys = []; let j = i + 1;
      while (j < lines.length && lines[j].trim().startsWith('_atom_site.')) { keys.push(lines[j].trim().slice(11).split(/\s/)[0]); j++; }
      const k = (n) => keys.indexOf(n);
      const iG = k('group_PDB'), iX = k('Cartn_x'), iY = k('Cartn_y'), iZ = k('Cartn_z'), iE = k('type_symbol'),
        iN = k('auth_atom_id') >= 0 ? k('auth_atom_id') : k('label_atom_id'),
        iR = k('auth_comp_id') >= 0 ? k('auth_comp_id') : k('label_comp_id'),
        iC = k('auth_asym_id') >= 0 ? k('auth_asym_id') : k('label_asym_id'),
        iS = k('auth_seq_id') >= 0 ? k('auth_seq_id') : k('label_seq_id'),
        iA = k('label_alt_id'), iO = k('occupancy'), iB = k('B_iso_or_equiv'), iM = k('pdbx_PDB_model_num'), iEnt = k('label_entity_id');
      let firstModel = null;
      for (; j < lines.length; j++) {
        const t = lines[j].trim();
        if (!t || t === '#' || t.startsWith('loop_') || t.startsWith('_')) break;
        const f = cifTokens(t);
        if (f.length < keys.length) continue;
        if (iM >= 0) { if (firstModel === null) firstModel = f[iM]; else if (f[iM] !== firstModel) continue; }
        const name = f[iN];
        if (iEnt >= 0 && !((f[iC] || 'A') in chainEntity) && f[iG] === 'ATOM') chainEntity[f[iC] || 'A'] = f[iEnt];
        atoms.push({
          het: f[iG] === 'HETATM', serial: atoms.length + 1, name, rawName: null,
          altLoc: iA >= 0 && f[iA] !== '.' && f[iA] !== '?' ? f[iA] : ' ', resName: f[iR], chain: (f[iC] || 'A'),
          resSeq: Number(f[iS]) || 0, iCode: ' ', x: Number(f[iX]), y: Number(f[iY]), z: Number(f[iZ]),
          occ: iO >= 0 ? Number(f[iO]) || 1 : 1, b: iB >= 0 ? Number(f[iB]) || 0 : 0,
          element: guessElement(name, iE >= 0 ? f[iE] : ''),
        });
      }
      i = j - 1;
    }
  }
  const cr = cell.length_a ? { cell: [cell.length_a, cell.length_b, cell.length_c, cell.angle_alpha, cell.angle_beta, cell.angle_gamma], spg: '' } : null;
  if (entityDesc.__single != null) entityDesc[entityDesc.__single] = entityDesc.__desc;
  const chainNames = {};
  for (const c in chainEntity) if (entityDesc[chainEntity[c]] && entityDesc[chainEntity[c]] !== '?') chainNames[c] = entityDesc[chainEntity[c]];
  return { atoms, cryst: cr, chainNames };
}
function parseCoordinates(text) {
  if (/^\s*data_/m.test(text) && /_atom_site\./.test(text)) return parseCIF(text);
  return parsePDB(text);
}

const BACKBONE = new Set(['N', 'CA', 'C', 'O', 'CB', 'OXT']);
const WATER = new Set(['HOH', 'WAT', 'DOD', 'H2O']);

function chainSummary(parsed) {
  const map = new Map();
  for (const a of parsed.atoms) {
    if (!map.has(a.chain)) map.set(a.chain, { id: a.chain, name: (parsed.chainNames || {})[a.chain] || '', res: new Set(), atoms: 0, ligands: new Set(), waters: 0 });
    const c = map.get(a.chain);
    if (WATER.has(a.resName)) { c.waters++; continue; }
    if (a.element === 'H' || a.element === 'D') continue;
    const key = a.resSeq + '|' + a.iCode;
    if (a.het && a.resName !== 'MSE') { c.ligands.add(key + a.resName); continue; }
    c.res.add(key); c.atoms++;
  }
  return Array.from(map.values()).map((c) => ({ id: c.id, name: c.name, nres: c.res.size, natoms: c.atoms, nlig: c.ligands.size, waters: c.waters, polymer: c.res.size > 0 }));
}
function modelChains(model) { const out = []; for (const a of model.atoms) if (!out.includes(a.chain)) out.push(a.chain); return out; }
function chainMapping(model, nCopies) {
  // PDB has one character for the chain. Copy 1 keeps the original single-character IDs; everything else gets
  // a free character. If they run out (>62 chains), letters are reused with residue numbers offset by 1000
  // so every atom label stays unique.
  const orig = modelChains(model);
  const alphabet = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789'.split('');
  const taken = new Set(orig.filter((c) => c.length === 1));
  const pool = alphabet.filter((c) => !taken.has(c));
  let wrap = 0, cycle = 0;
  const next = () => {
    if (pool.length) return { id: pool.shift(), off: 0 };
    const id = alphabet[cycle % alphabet.length]; if (cycle % alphabet.length === alphabet.length - 1) wrap++; cycle++;
    return { id, off: 1000 * (wrap + 1) };
  };
  const maps = [], offsets = [];
  const firstUse = new Set();
  for (let k = 0; k < nCopies; k++) {
    const m = {}, o = {};
    for (const c of orig) {
      let v;
      if (k === 0 && c.length === 1 && !firstUse.has(c)) { v = { id: c, off: 0 }; firstUse.add(c); }
      else v = next();
      m[c] = v.id; o[c] = v.off;
    }
    maps.push(m); offsets.push(o);
  }
  maps.offsets = offsets;
  maps.overflow = wrap > 0 || cycle > 0;
  return maps;
}
function prepareModel(parsed, opts = {}) {
  const src = parsed.atoms;
  // pLDDT por resíduo (quando o modelo é AlphaFold, o B-factor guarda o pLDDT)
  const resKey = (a) => a.chain + '|' + a.resSeq + '|' + a.iCode;
  const resB = new Map();
  for (const a of src) if (a.name === 'CA') resB.set(resKey(a), a.b);
  const kept = [];
  const chainSet = opts.chains && opts.chains.length ? new Set(opts.chains) : null;
  for (const a of src) {
    if (chainSet && !chainSet.has(a.chain)) continue;
    if (WATER.has(a.resName)) continue;
    if (a.element === 'H' || a.element === 'D') continue;
    if (!(a.altLoc === ' ' || a.altLoc === 'A' || a.altLoc === '1' || a.altLoc === '')) continue;
    if (a.het && !opts.keepHetero && a.resName !== 'MSE') continue;
    if (opts.polyAla && !BACKBONE.has(a.name)) continue;
    if (opts.plddtCut != null && opts.plddtCut > 0) {
      const b = resB.has(resKey(a)) ? resB.get(resKey(a)) : a.b;
      if (b < opts.plddtCut) continue;
    }
    if (![a.x, a.y, a.z].every(isFinite)) continue;
    kept.push(a);
  }
  if (kept.length < 10) throw new Error(chainSet ? 'Fewer than 10 protein atoms in the selected chains.' : 'Fewer than 10 atoms left in the model after filtering.');
  let cx = 0, cy = 0, cz = 0;
  for (const a of kept) { cx += a.x; cy += a.y; cz += a.z; }
  const n = kept.length; cx /= n; cy /= n; cz /= n;
  const xyzw = new Float32Array(n * 4);
  let sz2 = 0;
  for (const a of kept) { const z = ELEMENT_Z[a.element] || 6; sz2 += z * z; }
  const norm = 1 / Math.sqrt(sz2);
  let rmax = 0, r2sum = 0;
  const residues = new Set();
  const ca = [];
  kept.forEach((a, i) => {
    const x = a.x - cx, y = a.y - cy, z = a.z - cz;
    xyzw[i * 4] = x; xyzw[i * 4 + 1] = y; xyzw[i * 4 + 2] = z;
    xyzw[i * 4 + 3] = (ELEMENT_Z[a.element] || 6) * norm;
    const r2 = x * x + y * y + z * z; rmax = Math.max(rmax, r2); r2sum += r2;
    residues.add(resKey(a));
    if (a.name === 'CA') ca.push(x, y, z);
  });
  if (ca.length < 9) for (let i = 0; i < n; i += 8) ca.push(xyzw[i * 4], xyzw[i * 4 + 1], xyzw[i * 4 + 2]);
  return {
    atoms: kept, center: [cx, cy, cz], xyzw, natoms: n, radius: Math.sqrt(rmax), rmsRadius: Math.sqrt(r2sum / n),
    nres: residues.size, ca: new Float32Array(ca), mass: residues.size * 110,
  };
}

function poseCartesian(model, pose, cell) {
  // posição cartesiana de cada átomo: R·(x - c) + O·t
  const R = quatToMat(pose.q), T = M3.vec(cell.O, pose.t);
  return (x, y, z) => { const v = M3.vec(R, [x, y, z]); return [v[0] + T[0], v[1] + T[1], v[2] + T[2]]; };
}


// ------------------------------------------------------------------ mmCIF from a PDB text (placed model)
function pdbToMmcif(pdbText, name) {
  const q = (v) => { v = String(v == null ? '' : v).trim(); if (!v) return '.'; return /[\s'"]/.test(v) || /^[_#$;\[\]]/.test(v) ? `'${v.replace(/'/g, '')}'` : v; };
  const L = ['data_' + String(name || 'model').replace(/[^A-Za-z0-9_.-]/g, '_'), '#'];
  const cry = pdbText.split(/\r?\n/).find((l) => l.startsWith('CRYST1'));
  if (cry) {
    const c = [cry.slice(6, 15), cry.slice(15, 24), cry.slice(24, 33), cry.slice(33, 40), cry.slice(40, 47), cry.slice(47, 54)].map(Number);
    ['length_a', 'length_b', 'length_c', 'angle_alpha', 'angle_beta', 'angle_gamma'].forEach((k, i) => L.push(`_cell.${k} ${c[i]}`));
    L.push(`_symmetry.space_group_name_H-M ${q(cry.slice(55, 66))}`, '#');
  }
  const rem = pdbText.split(/\r?\n/).filter((l) => /^REMARK\s+\S/.test(l)).map((l) => l.slice(6).trim().replace(/^\d+\s*/, '')).filter(Boolean);
  if (rem.length) L.push('_struct.title ' + q(rem[0].slice(0, 200)), '#');
  L.push('loop_', ...['group_PDB', 'id', 'type_symbol', 'label_atom_id', 'label_alt_id', 'label_comp_id', 'label_asym_id', 'label_entity_id', 'label_seq_id', 'pdbx_PDB_ins_code', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'occupancy', 'B_iso_or_equiv', 'auth_seq_id', 'auth_comp_id', 'auth_asym_id', 'auth_atom_id', 'pdbx_PDB_model_num'].map((k) => '_atom_site.' + k));
  let n = 0;
  for (const l of pdbText.split(/\r?\n/)) {
    if (!/^(ATOM  |HETATM)/.test(l)) continue;
    n++;
    const atom = l.slice(12, 16).trim(), res = l.slice(17, 20).trim(), ch = l.slice(21, 22).trim() || 'A', seq = l.slice(22, 26).trim(), ins = l.slice(26, 27).trim();
    const el = (l.slice(76, 78).trim() || atom.replace(/[^A-Za-z]/g, '').slice(0, 1)).toUpperCase();
    L.push([l.slice(0, 6).trim(), n, el, q(atom), q(l.slice(16, 17)), res, ch, 1, seq, q(ins), Number(l.slice(30, 38)).toFixed(3), Number(l.slice(38, 46)).toFixed(3), Number(l.slice(46, 54)).toFixed(3), (Number(l.slice(54, 60)) || 1).toFixed(2), (Number(l.slice(60, 66)) || 0).toFixed(2), seq, res, ch, q(atom), 1].join(' '));
  }
  L.push('#');
  return L.join('\n') + '\n';
}

function writePDB(model, poses, cell, spgName, remarks = []) {
  const lines = [];
  for (const r of remarks) lines.push(('REMARK   1 ' + r).slice(0, 80));
  const p = cell.params;
  lines.push('CRYST1' + p[0].toFixed(3).padStart(9) + p[1].toFixed(3).padStart(9) + p[2].toFixed(3).padStart(9) +
    p[3].toFixed(2).padStart(7) + p[4].toFixed(2).padStart(7) + p[5].toFixed(2).padStart(7) + ' ' + (spgName || 'P 1').padEnd(11) + '   1');
  for (let i = 0; i < 3; i++)
    lines.push(`SCALE${i + 1}    ` + [0, 1, 2].map((j) => (Math.abs(cell.M[i * 3 + j]) < 5e-7 ? 0 : cell.M[i * 3 + j]).toFixed(6).padStart(10)).join('') + '     0.00000');
  const maps = chainMapping(model, poses.length);
  let serial = 1;
  poses.forEach((pose, ci) => {
    const f = poseCartesian(model, pose, cell);
    let prevCh = null;
    model.atoms.forEach((a, i) => {
      const ch = maps[ci][a.chain] || 'A';
      const resOut = a.resSeq + (maps.offsets[ci][a.chain] || 0);
      if (prevCh !== null && ch !== prevCh) lines.push('TER');
      prevCh = ch;
      const [x, y, z] = f(model.xyzw[i * 4], model.xyzw[i * 4 + 1], model.xyzw[i * 4 + 2]);
      const name = a.rawName && a.rawName.length === 4 ? a.rawName : (a.element.length === 1 && a.name.length < 4 ? ' ' + a.name : a.name).padEnd(4);
      lines.push((a.het ? 'HETATM' : 'ATOM  ') + String(serial++ % 100000).padStart(5) + ' ' + name.slice(0, 4) + ' ' +
        a.resName.padStart(3).slice(0, 3) + ' ' + ch + String(resOut).padStart(4) + (a.iCode || ' ') + '   ' +
        x.toFixed(3).padStart(8) + y.toFixed(3).padStart(8) + z.toFixed(3).padStart(8) +
        (a.occ || 1).toFixed(2).padStart(6) + (a.b || 0).toFixed(2).padStart(6) + '          ' + a.element.padStart(2));
    });
    lines.push('TER');
  });
  lines.push('END');
  return lines.join('\n') + '\n';
}

// ------------------------------------------------------------------ preparação das reflexões
function chothiaLeskRms(identity) { // identity em fração (0–1)
  const H = 1 - Math.max(0, Math.min(1, identity));
  // floor of 0.8 Å: even a model with the same sequence differs from the crystal by coordinate error,
  // loop and domain movements; 0.4 Å would give full weight to high-resolution terms the model cannot fit
  return Math.max(0.8, 0.40 * Math.exp(1.87 * H));
}

function prepareReflections(data, opts) {
  const { cell } = data;
  const sym = symmetryInfo(data.ops, cell);
  const MT = M3.T(cell.M);
  const dlow = opts.dlow || 1e9, dhigh = opts.dhigh || 0;
  const s2min = 1 / (dlow * dlow), s2max = 1 / (dhigh * dhigh);
  const rms = opts.rms != null ? opts.rms : 1.5;
  const nOps = sym.nOps, nU = sym.uniq.length;
  const keep = [];
  for (let r = 0; r < data.n; r++) {
    const h = [data.hkl[r * 3], data.hkl[r * 3 + 1], data.hkl[r * 3 + 2]];
    if (h[0] === 0 && h[1] === 0 && h[2] === 0) continue;
    const q = M3.vec(MT, h);
    const s2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
    if (s2 < s2min || s2 > s2max) continue;
    const I = data.I[r];
    if (!isFinite(I)) continue;
    let eps = 0, absent = false;
    for (const op of sym.ops) {
      const S = op.R;
      const sh = [S[0] * h[0] + S[3] * h[1] + S[6] * h[2], S[1] * h[0] + S[4] * h[1] + S[7] * h[2], S[2] * h[0] + S[5] * h[1] + S[8] * h[2]];
      if (Math.abs(sh[0] - h[0]) < 1e-6 && Math.abs(sh[1] - h[1]) < 1e-6 && Math.abs(sh[2] - h[2]) < 1e-6) {
        eps++;
        const b = h[0] * op.t[0] + h[1] * op.t[1] + h[2] * op.t[2];
        if (Math.abs(b - Math.round(b)) > 1e-3) absent = true;
      }
    }
    if (absent) continue;
    keep.push({ r, h, s2, I: Math.max(I, 0), eps });
  }
  if (keep.length < 50) throw new Error(`Only ${keep.length} reflections in the resolution range; widen it.`);
  // subamostragem uniforme (para o modo CPU)
  let sel = keep;
  if (opts.maxRefl && keep.length > opts.maxRefl) {
    const sorted = keep.slice().sort((a, b) => a.s2 - b.s2);
    const step = sorted.length / opts.maxRefl;
    sel = [];
    for (let i = 0; i < opts.maxRefl; i++) sel.push(sorted[Math.floor(i * step)]);
  }
  // normalização em E² por bins de resolução (com interpolação linear entre centros)
  const sorted = keep.slice().sort((a, b) => a.s2 - b.s2);
  const nb = Math.max(4, Math.min(30, Math.floor(sorted.length / 150)));
  const centers = [], means = [];
  for (let b = 0; b < nb; b++) {
    const i0 = Math.floor(b * sorted.length / nb), i1 = Math.floor((b + 1) * sorted.length / nb);
    let si = 0, ss = 0;
    for (let i = i0; i < i1; i++) { si += sorted[i].I / sorted[i].eps; ss += sorted[i].s2; }
    centers.push(ss / (i1 - i0)); means.push(Math.max(si / (i1 - i0), 1e-12));
  }
  const meanAt = (s2) => {
    if (s2 <= centers[0]) return means[0];
    if (s2 >= centers[nb - 1]) return means[nb - 1];
    let b = 0; while (centers[b + 1] < s2) b++;
    const f = (s2 - centers[b]) / (centers[b + 1] - centers[b]);
    return Math.exp(Math.log(means[b]) * (1 - f) + Math.log(means[b + 1]) * f);
  };
  const nr = sel.length;
  const rd = new Float32Array(nr * 4);
  const pRF = new Float32Array(nr * nU * 4), pAll = new Float32Array(nr * nOps * 4), aAll = new Float32Array(nr * nOps * 4);
  const hkl = new Int32Array(nr * 3);
  let sw = 0, swy = 0, swyy = 0;
  const dfac = (2 * Math.PI * Math.PI / 3) * rms * rms;
  sel.forEach((e, r) => {
    const { h } = e;
    hkl.set(h, r * 3);
    const y = Math.min(e.I / (e.eps * meanAt(e.s2)), 10);
    const w = Math.exp(-2 * dfac * e.s2);
    rd[r * 4] = y; rd[r * 4 + 1] = w; rd[r * 4 + 2] = 1 / e.eps; rd[r * 4 + 3] = e.s2;
    sw += w; swy += w * y; swyy += w * y * y;
    sym.uniq.forEach((op, k) => {
      const S = op.R;
      const sh = [S[0] * h[0] + S[3] * h[1] + S[6] * h[2], S[1] * h[0] + S[4] * h[1] + S[7] * h[2], S[2] * h[0] + S[5] * h[1] + S[8] * h[2]];
      const p = M3.vec(MT, sh);
      pRF.set([p[0], p[1], p[2], 0], (r * nU + k) * 4);
    });
    sym.ops.forEach((op, k) => {
      const S = op.R;
      const sh = [S[0] * h[0] + S[3] * h[1] + S[6] * h[2], S[1] * h[0] + S[4] * h[1] + S[7] * h[2], S[2] * h[0] + S[5] * h[1] + S[8] * h[2]];
      const p = M3.vec(MT, sh);
      const b = h[0] * op.t[0] + h[1] * op.t[1] + h[2] * op.t[2];
      pAll.set([p[0], p[1], p[2], b - Math.floor(b)], (r * nOps + k) * 4);
      aAll.set([sh[0], sh[1], sh[2], 0], (r * nOps + k) * 4);
    });
  });
  const dmaxAct = 1 / Math.sqrt(sorted[0].s2), dminAct = 1 / Math.sqrt(sorted[sorted.length - 1].s2);
  return {
    nr, nU, nOps, rd, pRF, pAll, aAll, hkl, sw, swy, swyy, sym, rms,
    resRange: [dmaxAct, dminAct], nTotal: keep.length,
  };
}

function ccFromSums(sw, sx, sxx, sxy, swy, swyy) {
  const num = sw * sxy - sx * swy;
  const den = (sw * sxx - sx * sx) * (sw * swyy - swy * swy);
  return den > 0 ? num / Math.sqrt(den) : 0;
}
function ccOfF(F, refl) {
  let sx = 0, sxx = 0, sxy = 0;
  for (let r = 0; r < refl.nr; r++) {
    const x = (F[2 * r] * F[2 * r] + F[2 * r + 1] * F[2 * r + 1]) * refl.rd[r * 4 + 2];
    const w = refl.rd[r * 4 + 1];
    sx += w * x; sxx += w * x * x; sxy += w * x * refl.rd[r * 4];
  }
  return ccFromSums(refl.sw, sx, sxx, sxy, refl.swy, refl.swyy);
}

// ------------------------------------------------------------------ amostragem de rotações
function superFibonacciRotations(n) {
  const phi = Math.SQRT2, psi = 1.533751168755204288118041;
  const out = []; const N = 2 * n;
  for (let i = 0; i < N; i++) {
    const s = i + 0.5, r = Math.sqrt(s / N), R = Math.sqrt(1 - s / N);
    const a = TAU * s / phi, b = TAU * s / psi;
    const w = R * Math.cos(b);
    if (w < 0) continue;
    out.push([w, r * Math.sin(a), r * Math.cos(a), R * Math.sin(b)]);
  }
  return out;
}
function rotationsForStep(stepDeg) {
  const d = stepDeg * D2R;
  return superFibonacciRotations(Math.ceil(8 * Math.PI * Math.PI / (d * d * d)));
}
function packQuats(list) {
  const f = new Float32Array(list.length * 4);
  list.forEach((q, i) => { f[i * 4] = q[1]; f[i * 4 + 1] = q[2]; f[i * 4 + 2] = q[3]; f[i * 4 + 3] = q[0]; });
  return f;
}
function packPoses(list) {
  const f = new Float32Array(list.length * 8);
  list.forEach((p, i) => {
    f.set([p.q[1], p.q[2], p.q[3], p.q[0], p.t[0], p.t[1], p.t[2], 0], i * 8);
  });
  return f;
}

function gridSpec(model, dhigh, maxN) {
  const D = 2 * model.radius;
  const qmax = 1 / dhigh;
  let over = 3, n;
  for (;;) {
    const dq = 1 / (over * D);
    n = 2 * Math.ceil(qmax / dq + 2) + 1;
    if (n <= maxN || over <= 2) return { n, dq, c: (n - 1) / 2, qmax: qmax + 1.5 * dq, oversample: over };
    over -= 0.25;
  }
}

// ------------------------------------------------------------------ backend CPU
const CPUBackend = {
  name: 'CPU',
  async intensityGrid(model, spec, progress) {
    const { n, dq, c, qmax } = spec;
    const N3 = n * n * n;
    const re = new Float64Array(N3), im = new Float64Array(N3);
    const ex = new Float64Array(2 * n), ey = new Float64Array(2 * n), ez = new Float64Array(2 * n);
    const rad = qmax / dq, rad2 = rad * rad;
    const na = model.natoms, A = model.xyzw;
    for (let a = 0; a < na; a++) {
      const x = A[a * 4], y = A[a * 4 + 1], z = A[a * 4 + 2], w = A[a * 4 + 3];
      for (let i = 0; i < n; i++) {
        const q = (i - c) * dq;
        ex[2 * i] = Math.cos(TAU * q * x) * w; ex[2 * i + 1] = Math.sin(TAU * q * x) * w;
        ey[2 * i] = Math.cos(TAU * q * y); ey[2 * i + 1] = Math.sin(TAU * q * y);
        ez[2 * i] = Math.cos(TAU * q * z); ez[2 * i + 1] = Math.sin(TAU * q * z);
      }
      for (let i = 0; i < n; i++) {
        const di = i - c;
        if (di * di > rad2) continue;
        for (let j = 0; j < n; j++) {
          const dj = j - c;
          const rem = rad2 - di * di - dj * dj;
          if (rem < 0) continue;
          const kmax = Math.min(n - 1, Math.floor(c + Math.sqrt(rem)));
          const axr = ex[2 * i] * ey[2 * j] - ex[2 * i + 1] * ey[2 * j + 1];
          const axi = ex[2 * i] * ey[2 * j + 1] + ex[2 * i + 1] * ey[2 * j];
          let idx = (i * n + j) * n + c;
          for (let k = c; k <= kmax; k++, idx++) {
            re[idx] += axr * ez[2 * k] - axi * ez[2 * k + 1];
            im[idx] += axr * ez[2 * k + 1] + axi * ez[2 * k];
          }
        }
      }
      if (progress && (a & 255) === 0) await progress(a / na);
    }
    const g = new Float32Array(N3);
    for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) for (let k = c; k < n; k++) {
      const idx = (i * n + j) * n + k;
      const v = re[idx] * re[idx] + im[idx] * im[idx];
      g[idx] = v;
      g[((n - 1 - i) * n + (n - 1 - j)) * n + (n - 1 - k)] = v;
    }
    return { data: g, n, dq, c };
  },

  async rotationScores(grid, refl, quats, progress) {
    const nq = quats.length / 4, out = new Float32Array(nq);
    const { n, c } = grid, inv = 1 / grid.dq, g = grid.data, nn = n * n;
    const { nr, nU, pRF, rd } = refl;
    for (let qi = 0; qi < nq; qi++) {
      const R = quatToMat([quats[qi * 4 + 3], quats[qi * 4], quats[qi * 4 + 1], quats[qi * 4 + 2]]);
      let sx = 0, sxx = 0, sxy = 0;
      for (let r = 0; r < nr; r++) {
        let x = 0;
        for (let k = 0; k < nU; k++) {
          const o = (r * nU + k) * 4, px = pRF[o], py = pRF[o + 1], pz = pRF[o + 2];
          // q = Rᵀ p
          const gx = (R[0] * px + R[3] * py + R[6] * pz) * inv + c;
          const gy = (R[1] * px + R[4] * py + R[7] * pz) * inv + c;
          const gz = (R[2] * px + R[5] * py + R[8] * pz) * inv + c;
          const i0 = Math.floor(gx), j0 = Math.floor(gy), k0 = Math.floor(gz);
          if (i0 < 0 || j0 < 0 || k0 < 0 || i0 >= n - 1 || j0 >= n - 1 || k0 >= n - 1) continue;
          const dx = gx - i0, dy = gy - j0, dz = gz - k0;
          const b = (i0 * n + j0) * n + k0;
          const c00 = g[b] + (g[b + nn] - g[b]) * dx;
          const c01 = g[b + 1] + (g[b + nn + 1] - g[b + 1]) * dx;
          const c10 = g[b + n] + (g[b + nn + n] - g[b + n]) * dx;
          const c11 = g[b + n + 1] + (g[b + nn + n + 1] - g[b + n + 1]) * dx;
          const c0 = c00 + (c10 - c00) * dy, c1 = c01 + (c11 - c01) * dy;
          x += c0 + (c1 - c0) * dz;
        }
        x *= rd[r * 4 + 2];
        const w = rd[r * 4 + 1];
        sx += w * x; sxx += w * x * x; sxy += w * x * rd[r * 4];
      }
      out[qi] = ccFromSums(refl.sw, sx, sxx, sxy, refl.swy, refl.swyy);
      if (progress && (qi & 127) === 0) await progress(qi / nq);
    }
    return out;
  },

  async modelSF(model, refl, q) {
    const R = quatToMat(q);
    const { nr, nOps, pAll } = refl;
    const out = new Float32Array(nr * nOps * 2);
    const A = model.xyzw, na = model.natoms;
    for (let i = 0; i < nr * nOps; i++) {
      const px = pAll[i * 4], py = pAll[i * 4 + 1], pz = pAll[i * 4 + 2], b = pAll[i * 4 + 3];
      const qx = R[0] * px + R[3] * py + R[6] * pz, qy = R[1] * px + R[4] * py + R[7] * pz, qz = R[2] * px + R[5] * py + R[8] * pz;
      let re = 0, im = 0;
      for (let a = 0; a < na; a++) {
        const ph = TAU * (qx * A[a * 4] + qy * A[a * 4 + 1] + qz * A[a * 4 + 2]);
        re += A[a * 4 + 3] * Math.cos(ph); im += A[a * 4 + 3] * Math.sin(ph);
      }
      const cb = Math.cos(TAU * b), sb = Math.sin(TAU * b);
      out[2 * i] = re * cb - im * sb; out[2 * i + 1] = re * sb + im * cb;
    }
    return out;
  },

  async translationScores(refl, c, ff, box, progress) {
    const [nx, ny, nz] = box.count, [Nx, Ny, Nz] = box.full;
    const { nr, nOps, aAll, rd } = refl;
    const nrk = nr * nOps;
    const tab = (m) => { const t = new Float64Array(2 * m); for (let i = 0; i < m; i++) { t[2 * i] = Math.cos(TAU * i / m); t[2 * i + 1] = Math.sin(TAU * i / m); } return t; };
    const TX = tab(Nx), TY = tab(Ny), TZ = tab(Nz);
    const ia = new Int32Array(nrk), ib = new Int32Array(nrk), ic = new Int32Array(nrk);
    for (let i = 0; i < nrk; i++) { ia[i] = aAll[i * 4]; ib[i] = aAll[i * 4 + 1]; ic[i] = aAll[i * 4 + 2]; }
    const mod = (v, m) => ((v % m) + m) % m;
    const out = new Float32Array(nx * ny * nz);
    const cuv = new Float64Array(2 * nrk);
    for (let u = 0; u < nx; u++) {
      for (let v = 0; v < ny; v++) {
        for (let i = 0; i < nrk; i++) {
          const xi = 2 * mod(ia[i] * u, Nx), yi = 2 * mod(ib[i] * v, Ny);
          const er = TX[xi] * TY[yi] - TX[xi + 1] * TY[yi + 1], ei = TX[xi] * TY[yi + 1] + TX[xi + 1] * TY[yi];
          cuv[2 * i] = c[2 * i] * er - c[2 * i + 1] * ei; cuv[2 * i + 1] = c[2 * i] * ei + c[2 * i + 1] * er;
        }
        for (let w = 0; w < nz; w++) {
          let sx = 0, sxx = 0, sxy = 0;
          for (let r = 0; r < nr; r++) {
            let Fr = ff ? ff[2 * r] : 0, Fi = ff ? ff[2 * r + 1] : 0;
            for (let k = 0; k < nOps; k++) {
              const i = r * nOps + k, zi = 2 * mod(ic[i] * w, Nz);
              Fr += cuv[2 * i] * TZ[zi] - cuv[2 * i + 1] * TZ[zi + 1];
              Fi += cuv[2 * i] * TZ[zi + 1] + cuv[2 * i + 1] * TZ[zi];
            }
            const x = (Fr * Fr + Fi * Fi) * rd[r * 4 + 2], wt = rd[r * 4 + 1];
            sx += wt * x; sxx += wt * x * x; sxy += wt * x * rd[r * 4];
          }
          out[(u * ny + v) * nz + w] = ccFromSums(refl.sw, sx, sxx, sxy, refl.swy, refl.swyy);
        }
      }
      if (progress) await progress((u + 1) / nx);
    }
    return out;
  },

  async fcalc(hs, atoms, el, fe, nel, progress) {
    const nr = hs.length / 4, na = atoms.length / 4;
    const out = new Float32Array(nr * 2);
    for (let r = 0; r < nr; r++) {
      const h = hs[r * 4], k = hs[r * 4 + 1], l = hs[r * 4 + 2], s2 = hs[r * 4 + 3];
      let re = 0, im = 0;
      for (let a = 0; a < na; a++) {
        const f = fe[r * nel + el[a]] * Math.exp(-0.25 * atoms[a * 4 + 3] * s2);
        const ph = TAU * (h * atoms[a * 4] + k * atoms[a * 4 + 1] + l * atoms[a * 4 + 2]);
        re += f * Math.cos(ph); im += f * Math.sin(ph);
      }
      out[2 * r] = re; out[2 * r + 1] = im;
      if (progress && (r & 255) === 0) await progress(r / nr);
    }
    return out;
  },

  async poseScores(model, refl, poses, ff) {
    const out = new Float32Array(poses.length);
    const { nr, nOps, aAll } = refl;
    const cache = new Map();
    for (let pi = 0; pi < poses.length; pi++) {
      const key = poses[pi].q.join(',');
      if (!cache.has(key)) cache.set(key, await this.modelSF(model, refl, poses[pi].q));
      const c = cache.get(key);
      const t = poses[pi].t;
      const F = new Float64Array(2 * nr);
      for (let r = 0; r < nr; r++) {
        let Fr = ff ? ff[2 * r] : 0, Fi = ff ? ff[2 * r + 1] : 0;
        for (let k = 0; k < nOps; k++) {
          const i = r * nOps + k;
          const ph = TAU * (aAll[i * 4] * t[0] + aAll[i * 4 + 1] * t[1] + aAll[i * 4 + 2] * t[2]);
          const cs = Math.cos(ph), sn = Math.sin(ph);
          Fr += c[2 * i] * cs - c[2 * i + 1] * sn; Fi += c[2 * i] * sn + c[2 * i + 1] * cs;
        }
        F[2 * r] = Fr; F[2 * r + 1] = Fi;
      }
      out[pi] = ccOfF(F, refl);
    }
    return out;
  },
};

// ------------------------------------------------------------------ backend WebGPU
const WGSL_COMMON = /* wgsl */`
const TAU: f32 = 6.283185307179586;
fn invrot(q: vec4<f32>, v: vec3<f32>) -> vec3<f32> {
  let u = -q.xyz;
  let t = 2.0 * cross(u, v);
  return v + q.w * t + cross(u, t);
}
fn cmul(a: vec2<f32>, b: vec2<f32>) -> vec2<f32> { return vec2<f32>(a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x); }
fn ccsum(t: vec4<f32>, sw: f32, swy: f32, swyy: f32) -> f32 {
  let num = sw * t.z - t.x * swy;
  let den = (sw * t.y - t.x * t.x) * (sw * swyy - swy * swy);
  if (den <= 0.0) { return 0.0; }
  return num / sqrt(den);
}
`;

const WGSL_GRID = WGSL_COMMON + /* wgsl */`
struct GP { off: u32, count: u32, n: u32, natoms: u32, dq: f32, c: f32, qmax2: f32, pad: f32 };
@group(0) @binding(0) var<uniform> P: GP;
@group(0) @binding(1) var<storage, read> atoms: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read_write> grid: array<f32>;
var<workgroup> tile: array<vec4<f32>, 64>;
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
  let lid = (wid.x + wid.y * nwg.x) * 64u + li;
  let valid = lid < P.count;
  let idx = P.off + lid;
  let n = P.n;
  var q = vec3<f32>(0.0);
  if (valid) {
    let i = idx / (n * n); let j = (idx / n) % n; let k = idx % n;
    q = (vec3<f32>(f32(i), f32(j), f32(k)) - vec3<f32>(P.c)) * P.dq;
  }
  let inside = valid && dot(q, q) <= P.qmax2;
  var re = 0.0; var im = 0.0;
  let ntiles = (P.natoms + 63u) / 64u;
  for (var t = 0u; t < ntiles; t = t + 1u) {
    let ai = t * 64u + li;
    if (ai < P.natoms) { tile[li] = atoms[ai]; } else { tile[li] = vec4<f32>(0.0); }
    workgroupBarrier();
    if (inside) {
      for (var m = 0u; m < 64u; m = m + 1u) {
        let a = tile[m];
        let ph = TAU * fract(dot(q, a.xyz));
        re = re + a.w * cos(ph); im = im + a.w * sin(ph);
      }
    }
    workgroupBarrier();
  }
  if (valid) { grid[idx] = select(0.0, re * re + im * im, inside); }
}`;

const WGSL_ROT = WGSL_COMMON + /* wgsl */`
struct RP { off: u32, count: u32, n: u32, nrefl: u32, nk: u32, p0: u32, p1: u32, p2: u32,
            c: f32, invdq: f32, sw: f32, swy: f32, swyy: f32, p3: f32, p4: f32, p5: f32 };
@group(0) @binding(0) var<uniform> P: RP;
@group(0) @binding(1) var<storage, read> grid: array<f32>;
@group(0) @binding(2) var<storage, read> pv: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read> rd: array<vec4<f32>>;
@group(0) @binding(4) var<storage, read> quats: array<vec4<f32>>;
@group(0) @binding(5) var<storage, read_write> outv: array<f32>;
var<workgroup> red: array<vec4<f32>, 64>;
fn gv(i: i32, j: i32, k: i32, n: i32) -> f32 { return grid[(i * n + j) * n + k]; }
fn interp(x: vec3<f32>) -> f32 {
  let n = i32(P.n);
  let f = floor(x);
  let i0 = vec3<i32>(f);
  if (i0.x < 0 || i0.y < 0 || i0.z < 0 || i0.x >= n - 1 || i0.y >= n - 1 || i0.z >= n - 1) { return 0.0; }
  let d = x - f;
  let c00 = mix(gv(i0.x, i0.y, i0.z, n), gv(i0.x + 1, i0.y, i0.z, n), d.x);
  let c01 = mix(gv(i0.x, i0.y, i0.z + 1, n), gv(i0.x + 1, i0.y, i0.z + 1, n), d.x);
  let c10 = mix(gv(i0.x, i0.y + 1, i0.z, n), gv(i0.x + 1, i0.y + 1, i0.z, n), d.x);
  let c11 = mix(gv(i0.x, i0.y + 1, i0.z + 1, n), gv(i0.x + 1, i0.y + 1, i0.z + 1, n), d.x);
  return mix(mix(c00, c10, d.y), mix(c01, c11, d.y), d.z);
}
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
  let wl = wid.x + wid.y * nwg.x;
  if (wl >= P.count) { return; }
  let rot = P.off + wl;
  let qv = quats[rot];
  var acc = vec4<f32>(0.0);
  for (var r = li; r < P.nrefl; r = r + 64u) {
    let d = rd[r];
    var x = 0.0;
    for (var k = 0u; k < P.nk; k = k + 1u) {
      let q = invrot(qv, pv[r * P.nk + k].xyz);
      x = x + interp(q * P.invdq + vec3<f32>(P.c));
    }
    x = x * d.z;
    acc = acc + vec4<f32>(d.y * x, d.y * x * x, d.y * x * d.x, 0.0);
  }
  red[li] = acc;
  workgroupBarrier();
  for (var s = 32u; s > 0u; s = s >> 1u) {
    if (li < s) { red[li] = red[li] + red[li + s]; }
    workgroupBarrier();
  }
  if (li == 0u) { outv[rot] = ccsum(red[0], P.sw, P.swy, P.swyy); }
}`;

const WGSL_SF = WGSL_COMMON + /* wgsl */`
struct SP { off: u32, count: u32, natoms: u32, pad: u32, q: vec4<f32> };
@group(0) @binding(0) var<uniform> P: SP;
@group(0) @binding(1) var<storage, read> atoms: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> pv: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read_write> outv: array<vec2<f32>>;
var<workgroup> tile: array<vec4<f32>, 64>;
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
  let lid = (wid.x + wid.y * nwg.x) * 64u + li;
  let valid = lid < P.count;
  let idx = P.off + lid;
  var q = vec3<f32>(0.0);
  var b = 0.0;
  if (valid) { let p = pv[idx]; q = invrot(P.q, p.xyz); b = p.w; }
  var G = vec2<f32>(0.0);
  let ntiles = (P.natoms + 63u) / 64u;
  for (var t = 0u; t < ntiles; t = t + 1u) {
    let ai = t * 64u + li;
    if (ai < P.natoms) { tile[li] = atoms[ai]; } else { tile[li] = vec4<f32>(0.0); }
    workgroupBarrier();
    if (valid) {
      for (var m = 0u; m < 64u; m = m + 1u) {
        let a = tile[m];
        let ph = TAU * fract(dot(q, a.xyz));
        G = G + a.w * vec2<f32>(cos(ph), sin(ph));
      }
    }
    workgroupBarrier();
  }
  if (valid) {
    let ph = TAU * b;
    outv[idx] = cmul(G, vec2<f32>(cos(ph), sin(ph)));
  }
}`;

const WGSL_TF = WGSL_COMMON + /* wgsl */`
struct TP { off: u32, count: u32, nrefl: u32, nk: u32, nx: u32, ny: u32, nz: u32, fx: u32,
            fy: u32, fz: u32, pa: u32, pb: u32, sw: f32, swy: f32, swyy: f32, pad2: f32 };
@group(0) @binding(0) var<uniform> P: TP;
@group(0) @binding(1) var<storage, read> av: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> cv: array<vec2<f32>>;
@group(0) @binding(3) var<storage, read> ff: array<vec2<f32>>;
@group(0) @binding(4) var<storage, read> rd: array<vec4<f32>>;
@group(0) @binding(5) var<storage, read_write> outv: array<f32>;
var<workgroup> red: array<vec4<f32>, 64>;
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
  let wl = wid.x + wid.y * nwg.x;
  if (wl >= P.count) { return; }
  let tid = P.off + wl;
  let u = tid / (P.ny * P.nz);
  let v = (tid / P.nz) % P.ny;
  let w = tid % P.nz;
  let t = vec3<f32>(f32(u) / f32(P.fx), f32(v) / f32(P.fy), f32(w) / f32(P.fz));
  var acc = vec4<f32>(0.0);
  for (var r = li; r < P.nrefl; r = r + 64u) {
    var F = ff[r];
    for (var k = 0u; k < P.nk; k = k + 1u) {
      let i = r * P.nk + k;
      let ph = TAU * fract(dot(av[i].xyz, t));
      F = F + cmul(cv[i], vec2<f32>(cos(ph), sin(ph)));
    }
    let d = rd[r];
    let x = dot(F, F) * d.z;
    acc = acc + vec4<f32>(d.y * x, d.y * x * x, d.y * x * d.x, 0.0);
  }
  red[li] = acc;
  workgroupBarrier();
  for (var s = 32u; s > 0u; s = s >> 1u) {
    if (li < s) { red[li] = red[li] + red[li + s]; }
    workgroupBarrier();
  }
  if (li == 0u) { outv[tid] = ccsum(red[0], P.sw, P.swy, P.swyy); }
}`;

const WGSL_POSE = WGSL_COMMON + /* wgsl */`
struct PP { off: u32, count: u32, nrefl: u32, nk: u32, natoms: u32, p0: u32, p1: u32, p2: u32,
            sw: f32, swy: f32, swyy: f32, p3: f32 };
@group(0) @binding(0) var<uniform> P: PP;
@group(0) @binding(1) var<storage, read> poses: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> pv: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read> av: array<vec4<f32>>;
@group(0) @binding(4) var<storage, read> atoms: array<vec4<f32>>;
@group(0) @binding(5) var<storage, read> ff: array<vec2<f32>>;
@group(0) @binding(6) var<storage, read> rd: array<vec4<f32>>;
@group(0) @binding(7) var<storage, read_write> outv: array<f32>;
var<workgroup> tile: array<vec4<f32>, 64>;
var<workgroup> red: array<vec4<f32>, 64>;
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
  let wl = wid.x + wid.y * nwg.x;
  if (wl >= P.count) { return; }
  let pid = P.off + wl;
  let qv = poses[2u * pid];
  let tv = poses[2u * pid + 1u].xyz;
  var acc = vec4<f32>(0.0);
  let nch = (P.nrefl + 63u) / 64u;
  let ntiles = (P.natoms + 63u) / 64u;
  for (var ch = 0u; ch < nch; ch = ch + 1u) {
    let r = ch * 64u + li;
    let vr = r < P.nrefl;
    var F = vec2<f32>(0.0);
    if (vr) { F = ff[r]; }
    for (var k = 0u; k < P.nk; k = k + 1u) {
      var q = vec3<f32>(0.0); var pw = 0.0; var a3 = vec3<f32>(0.0);
      if (vr) { let pp = pv[r * P.nk + k]; q = invrot(qv, pp.xyz); pw = pp.w; a3 = av[r * P.nk + k].xyz; }
      var G = vec2<f32>(0.0);
      for (var t = 0u; t < ntiles; t = t + 1u) {
        let ai = t * 64u + li;
        if (ai < P.natoms) { tile[li] = atoms[ai]; } else { tile[li] = vec4<f32>(0.0); }
        workgroupBarrier();
        if (vr) {
          for (var m = 0u; m < 64u; m = m + 1u) {
            let a = tile[m];
            let ph = TAU * fract(dot(q, a.xyz));
            G = G + a.w * vec2<f32>(cos(ph), sin(ph));
          }
        }
        workgroupBarrier();
      }
      if (vr) {
        let ph = TAU * fract(dot(a3, tv) + pw);
        F = F + cmul(G, vec2<f32>(cos(ph), sin(ph)));
      }
    }
    if (vr) {
      let d = rd[r];
      let x = dot(F, F) * d.z;
      acc = acc + vec4<f32>(d.y * x, d.y * x * x, d.y * x * d.x, 0.0);
    }
  }
  red[li] = acc;
  workgroupBarrier();
  for (var s = 32u; s > 0u; s = s >> 1u) {
    if (li < s) { red[li] = red[li] + red[li + s]; }
    workgroupBarrier();
  }
  if (li == 0u) { outv[pid] = ccsum(red[0], P.sw, P.swy, P.swyy); }
}`;

const WGSL_FC = WGSL_COMMON + /* wgsl */`
struct FP { off: u32, count: u32, natoms: u32, nel: u32 };
@group(0) @binding(0) var<uniform> P: FP;
@group(0) @binding(1) var<storage, read> hs: array<vec4<f32>>;
@group(0) @binding(2) var<storage, read> atoms: array<vec4<f32>>;
@group(0) @binding(3) var<storage, read> el: array<u32>;
@group(0) @binding(4) var<storage, read> fe: array<f32>;
@group(0) @binding(5) var<storage, read_write> outv: array<vec2<f32>>;
var<workgroup> tile: array<vec4<f32>, 64>;
var<workgroup> tel: array<u32, 64>;
@compute @workgroup_size(64)
fn main(@builtin(workgroup_id) wid: vec3<u32>, @builtin(num_workgroups) nwg: vec3<u32>, @builtin(local_invocation_index) li: u32) {
  let lid = (wid.x + wid.y * nwg.x) * 64u + li;
  let valid = lid < P.count;
  let idx = P.off + lid;
  var h = vec4<f32>(0.0);
  if (valid) { h = hs[idx]; }
  var G = vec2<f32>(0.0);
  let ntiles = (P.natoms + 63u) / 64u;
  for (var t = 0u; t < ntiles; t = t + 1u) {
    let ai = t * 64u + li;
    if (ai < P.natoms) { tile[li] = atoms[ai]; tel[li] = el[ai]; } else { tile[li] = vec4<f32>(0.0); tel[li] = 0u; }
    workgroupBarrier();
    if (valid) {
      let lim = min(64u, P.natoms - t * 64u);
      for (var m = 0u; m < lim; m = m + 1u) {
        let a = tile[m];
        let f = fe[idx * P.nel + tel[m]] * exp(-0.25 * a.w * h.w);
        let ph = TAU * fract(dot(h.xyz, a.xyz));
        G = G + f * vec2<f32>(cos(ph), sin(ph));
      }
    }
    workgroupBarrier();
  }
  if (valid) { outv[idx] = G; }
}`;

async function createGPUBackend(log) {
  const nav = typeof navigator !== 'undefined' ? navigator : null;
  if (!nav || !nav.gpu) return null;
  let adapter;
  try { adapter = await nav.gpu.requestAdapter({ powerPreference: 'high-performance' }); } catch (e) { return null; }
  if (!adapter) return null;
  const want = Math.min(adapter.limits.maxStorageBufferBindingSize, 1024 * 1024 * 1024);
  const device = await adapter.requestDevice({
    requiredLimits: { maxStorageBufferBindingSize: want, maxBufferSize: Math.min(adapter.limits.maxBufferSize, 1024 * 1024 * 1024) },
  });
  let lost = false;
  device.lost.then((info) => { lost = true; if (log) log('GPU lost: ' + (info.message || info.reason)); });
  const errors = [];
  device.addEventListener && device.addEventListener('uncapturederror', (e) => errors.push(e.error.message));
  const info = adapter.info || {};
  const U = GPUBufferUsage;
  const mk = (code) => device.createComputePipeline({ layout: 'auto', compute: { module: device.createShaderModule({ code }), entryPoint: 'main' } });
  const pipes = { grid: mk(WGSL_GRID), rot: mk(WGSL_ROT), sf: mk(WGSL_SF), tf: mk(WGSL_TF), pose: mk(WGSL_POSE), fc: mk(WGSL_FC) };
  const cache = new WeakMap();
  const align = (n) => Math.max(16, Math.ceil(n / 16) * 16);
  function storage(arr) {
    let b = cache.get(arr);
    if (!b) {
      b = device.createBuffer({ size: align(arr.byteLength), usage: U.STORAGE | U.COPY_DST | U.COPY_SRC });
      device.queue.writeBuffer(b, 0, arr.buffer, arr.byteOffset, arr.byteLength);
      cache.set(arr, b);
    }
    return b;
  }
  function temp(arr) {
    const b = device.createBuffer({ size: align(arr.byteLength), usage: U.STORAGE | U.COPY_DST });
    device.queue.writeBuffer(b, 0, arr.buffer, arr.byteOffset, arr.byteLength);
    return b;
  }
  function uniform(words) { // [{u: n} | {f: x}]
    const ab = new ArrayBuffer(align(words.length * 4));
    const u = new Uint32Array(ab), f = new Float32Array(ab);
    words.forEach((w, i) => { if ('u' in w) u[i] = w.u; else f[i] = w.f; });
    const b = device.createBuffer({ size: ab.byteLength, usage: U.UNIFORM | U.COPY_DST });
    device.queue.writeBuffer(b, 0, ab);
    return b;
  }
  function outBuf(bytes) { return device.createBuffer({ size: align(bytes), usage: U.STORAGE | U.COPY_SRC }); }
  async function readback(buf, bytes) {
    const rb = device.createBuffer({ size: align(bytes), usage: U.MAP_READ | U.COPY_DST });
    const enc = device.createCommandEncoder();
    enc.copyBufferToBuffer(buf, 0, rb, 0, align(bytes));
    device.queue.submit([enc.finish()]);
    await rb.mapAsync(GPUMapMode.READ);
    const out = new Float32Array(rb.getMappedRange().slice(0, bytes));
    rb.unmap(); rb.destroy();
    if (errors.length) throw new Error('WebGPU error: ' + errors.join('; '));
    if (lost) throw new Error('The GPU device was lost during the calculation.');
    return out;
  }
  function dispatch(pipe, uni, bufs, nWG) {
    const entries = [{ binding: 0, resource: { buffer: uni } }].concat(bufs.map((b, i) => ({ binding: i + 1, resource: { buffer: b } })));
    const bg = device.createBindGroup({ layout: pipe.getBindGroupLayout(0), entries });
    const enc = device.createCommandEncoder();
    const pass = enc.beginComputePass();
    pass.setPipeline(pipe); pass.setBindGroup(0, bg);
    const x = Math.min(nWG, 65535), y = Math.ceil(nWG / x);
    pass.dispatchWorkgroups(x, y);
    pass.end();
    device.queue.submit([enc.finish()]);
  }
  async function chunked(total, chunk, fn, progress) {
    for (let off = 0, i = 0; off < total; off += chunk, i++) {
      fn(off, Math.min(chunk, total - off));
      if (i % 4 === 3) { await device.queue.onSubmittedWorkDone(); if (progress) await progress(Math.min(1, (off + chunk) / total)); }
    }
    await device.queue.onSubmittedWorkDone();
  }
  return {
    name: 'WebGPU', adapterName: [info.vendor, info.architecture, info.device, info.description].filter(Boolean).join(' ') || 'GPU',
    async intensityGrid(model, spec, progress) {
      const { n, dq, c, qmax } = spec;
      const total = n * n * n;
      const g = outBuf(total * 4);
      const atoms = storage(model.xyzw);
      const chunk = Math.max(64, Math.floor(4e8 / Math.max(1, model.natoms) / 64) * 64);
      await chunked(total, chunk, (off, cnt) => {
        const uni = uniform([{ u: off }, { u: cnt }, { u: n }, { u: model.natoms }, { f: dq }, { f: c }, { f: qmax * qmax }, { f: 0 }]);
        dispatch(pipes.grid, uni, [atoms, g], Math.ceil(cnt / 64));
      }, progress);
      return { gpu: g, n, dq, c };
    },
    async rotationScores(grid, refl, quats, progress) {
      const nq = quats.length / 4;
      const out = outBuf(nq * 4);
      const qb = temp(quats);
      const pb = storage(refl.pRF), rb = storage(refl.rd);
      const chunk = Math.max(256, Math.floor(6e8 / (refl.nr * refl.nU * 8)));
      await chunked(nq, chunk, (off, cnt) => {
        const uni = uniform([{ u: off }, { u: cnt }, { u: grid.n }, { u: refl.nr }, { u: refl.nU }, { u: 0 }, { u: 0 }, { u: 0 },
          { f: grid.c }, { f: 1 / grid.dq }, { f: refl.sw }, { f: refl.swy }, { f: refl.swyy }, { f: 0 }, { f: 0 }, { f: 0 }]);
        dispatch(pipes.rot, uni, [grid.gpu, pb, rb, qb, out], cnt);
      }, progress);
      const res = await readback(out, nq * 4);
      out.destroy(); qb.destroy();
      return res;
    },
    async modelSF(model, refl, q) {
      const total = refl.nr * refl.nOps;
      const out = outBuf(total * 8);
      const uni = uniform([{ u: 0 }, { u: total }, { u: model.natoms }, { u: 0 }, { f: q[1] }, { f: q[2] }, { f: q[3] }, { f: q[0] }]);
      dispatch(pipes.sf, uni, [storage(model.xyzw), storage(refl.pAll), out], Math.ceil(total / 64));
      const res = await readback(out, total * 8);
      out.destroy();
      return res;
    },
    async translationScores(refl, c, ff, box, progress) {
      const [nx, ny, nz] = box.count, total = nx * ny * nz;
      const out = outBuf(total * 4);
      const cb = temp(c), fb = temp(ff || new Float32Array(refl.nr * 2));
      const ab = storage(refl.aAll), rb = storage(refl.rd);
      const chunk = Math.max(256, Math.floor(4e8 / (refl.nr * refl.nOps)));
      await chunked(total, chunk, (off, cnt) => {
        const uni = uniform([{ u: off }, { u: cnt }, { u: refl.nr }, { u: refl.nOps }, { u: nx }, { u: ny }, { u: nz }, { u: box.full[0] },
          { u: box.full[1] }, { u: box.full[2] }, { u: 0 }, { u: 0 }, { f: refl.sw }, { f: refl.swy }, { f: refl.swyy }, { f: 0 }]);
        dispatch(pipes.tf, uni, [ab, cb, fb, rb, out], cnt);
      }, progress);
      const res = await readback(out, total * 4);
      out.destroy(); cb.destroy(); fb.destroy();
      return res;
    },
    async poseScores(model, refl, poses, ff) {
      const np = poses.length;
      const out = outBuf(np * 4);
      const pb = temp(packPoses(poses)), fb = temp(ff || new Float32Array(refl.nr * 2));
      const per = refl.nr * refl.nOps * model.natoms;
      const chunk = Math.max(1, Math.floor(1.5e9 / per));
      await chunked(np, chunk, (off, cnt) => {
        const uni = uniform([{ u: off }, { u: cnt }, { u: refl.nr }, { u: refl.nOps }, { u: model.natoms }, { u: 0 }, { u: 0 }, { u: 0 },
          { f: refl.sw }, { f: refl.swy }, { f: refl.swyy }, { f: 0 }]);
        dispatch(pipes.pose, uni, [pb, storage(refl.pAll), storage(refl.aAll), storage(model.xyzw), fb, storage(refl.rd), out], cnt);
      });
      const res = await readback(out, np * 4);
      out.destroy(); pb.destroy(); fb.destroy();
      return res;
    },
    async fcalc(hs, atoms, el, fe, nel, progress) {
      const nr = hs.length / 4, na = atoms.length / 4;
      const out = outBuf(nr * 8);
      const hb = temp(hs), ab = temp(atoms), eb = temp(el), fb = temp(fe);
      const chunk = Math.max(64, Math.floor(3e8 / Math.max(1, na) / 64) * 64);
      await chunked(nr, chunk, (off, cnt) => {
        const uni = uniform([{ u: off }, { u: cnt }, { u: na }, { u: nel }]);
        dispatch(pipes.fc, uni, [hb, ab, eb, fb, out], Math.ceil(cnt / 64));
      }, progress);
      const res = await readback(out, nr * 8);
      out.destroy(); hb.destroy(); ab.destroy(); eb.destroy(); fb.destroy();
      return res;
    },
    destroy() { device.destroy(); },
  };
}

// ------------------------------------------------------------------ caixa de busca da translação
function searchBox(sym, cell, spacing, firstCopy) {
  // Para a 1ª cópia, a origem é livre: eixos polares (S·e = e para todo S) não precisam de busca e
  // deslocamentos de origem permitidos ((S−I)·o inteiro) reduzem o intervalo de cada eixo.
  const fr = [1, 1, 1];
  if (firstCopy) {
    for (let i = 0; i < 3; i++) {
      const polar = sym.ops.every((op) => [0, 1, 2].every((r) => Math.abs(op.R[r * 3 + i] - (r === i ? 1 : 0)) < 1e-6));
      if (polar) { fr[i] = 0; continue; }
      for (const f of [1 / 6, 1 / 4, 1 / 3, 1 / 2, 1]) {
        const ok = sym.ops.every((op) => [0, 1, 2].every((r) => {
          const v = (op.R[r * 3 + i] - (r === i ? 1 : 0)) * f;
          return Math.abs(v - Math.round(v)) < 1e-6;
        }));
        if (ok) { fr[i] = f; break; }
      }
    }
  }
  const full = [], count = [];
  for (let i = 0; i < 3; i++) {
    const den = fr[i] > 0 ? Math.round(1 / fr[i]) : 1;
    let N = Math.max(4, Math.ceil(cell.params[i] / spacing));
    N = Math.ceil(N / den) * den;
    full.push(N); count.push(fr[i] > 0 ? Math.round(N * fr[i]) : 1);
  }
  return { full, count, frac: fr, total: count[0] * count[1] * count[2] };
}

// ------------------------------------------------------------------ utilidades do pipeline
function stats(arr) {
  let s = 0, s2 = 0; const n = arr.length;
  for (let i = 0; i < n; i++) { s += arr[i]; s2 += arr[i] * arr[i]; }
  const m = s / n; return { mean: m, sd: Math.sqrt(Math.max(s2 / n - m * m, 1e-20)) };
}

function poseF(c, refl, t) { // F(h) de uma pose a partir de c = modelSF(R)
  const { nr, nOps, aAll } = refl;
  const F = new Float32Array(2 * nr);
  for (let r = 0; r < nr; r++) {
    let Fr = 0, Fi = 0;
    for (let k = 0; k < nOps; k++) {
      const i = r * nOps + k;
      const ph = TAU * (aAll[i * 4] * t[0] + aAll[i * 4 + 1] * t[1] + aAll[i * 4 + 2] * t[2]);
      const cs = Math.cos(ph), sn = Math.sin(ph);
      Fr += c[2 * i] * cs - c[2 * i + 1] * sn; Fi += c[2 * i] * sn + c[2 * i + 1] * cs;
    }
    F[2 * r] = Fr; F[2 * r + 1] = Fi;
  }
  return F;
}
async function fixedF(backend, model, refl, poses) {
  const F = new Float32Array(2 * refl.nr);
  for (const p of poses) {
    const c = await backend.modelSF(model, refl, p.q);
    const f = poseF(c, refl, p.t);
    for (let i = 0; i < F.length; i++) F[i] += f[i];
  }
  return F;
}

function pickRotationPeaks(quatList, scores, sym, nPeaks, minAngle) {
  const order = Array.from(scores.keys()).sort((a, b) => scores[b] - scores[a]);
  const acc = [];
  for (const idx of order) {
    if (acc.length >= nPeaks) break;
    const R = quatToMat(quatList[idx]);
    let ok = true;
    for (const a of acc) {
      for (const Sc of sym.cart) { if (rotAngle(R, M3.mul(Sc, a.R)) < minAngle) { ok = false; break; } }
      if (!ok) break;
    }
    if (ok) acc.push({ q: quatList[idx], R, score: scores[idx], index: idx });
  }
  return acc;
}

function pickTranslationPeaks(tf, box, cell, nPeaks, minDist) {
  const [nx, ny, nz] = box.count, [Nx, Ny, Nz] = box.full, per = box.frac;
  const at = (u, v, w) => tf[(((u + nx) % nx) * ny + ((v + ny) % ny)) * nz + ((w + nz) % nz)];
  const peaks = [];
  for (let u = 0; u < nx; u++) for (let v = 0; v < ny; v++) for (let w = 0; w < nz; w++) {
    const val = at(u, v, w);
    let isMax = true;
    for (let du = -1; du <= 1 && isMax; du++) for (let dv = -1; dv <= 1 && isMax; dv++) for (let dw = -1; dw <= 1; dw++) {
      if (!du && !dv && !dw) continue;
      if (at(u + du, v + dv, w + dw) > val) { isMax = false; break; }
    }
    if (isMax) peaks.push({ t: [u / Nx, v / Ny, w / Nz], score: val });
  }
  peaks.sort((a, b) => b.score - a.score);
  const acc = [];
  for (const p of peaks) {
    if (acc.length >= nPeaks) break;
    const far = acc.every((a) => {
      const d = p.t.map((x, i) => { if (!per[i]) return 0; const y = (x - a.t[i]) / per[i]; return (y - Math.round(y)) * per[i]; });
      const c = M3.vec(cell.O, d);
      return Math.hypot(c[0], c[1], c[2]) > minDist;
    });
    if (far) acc.push(p);
  }
  return acc;
}

function moleculeCA(model, pose, cell) { // posições fracionárias dos CA
  const R = quatToMat(pose.q), MR = M3.mul(cell.M, R);
  const ca = model.ca, n = ca.length / 3;
  const out = new Float64Array(n * 3);
  for (let i = 0; i < n; i++) {
    const v = M3.vec(MR, [ca[i * 3], ca[i * 3 + 1], ca[i * 3 + 2]]);
    out[i * 3] = v[0] + pose.t[0]; out[i * 3 + 1] = v[1] + pose.t[1]; out[i * 3 + 2] = v[2] + pose.t[2];
  }
  return out;
}
function symCopy(fr, op) {
  const n = fr.length / 3, out = new Float64Array(fr.length), S = op.R;
  for (let i = 0; i < n; i++) {
    const x = fr[i * 3], y = fr[i * 3 + 1], z = fr[i * 3 + 2];
    out[i * 3] = S[0] * x + S[1] * y + S[2] * z + op.t[0];
    out[i * 3 + 1] = S[3] * x + S[4] * y + S[5] * z + op.t[1];
    out[i * 3 + 2] = S[6] * x + S[7] * y + S[8] * z + op.t[2];
  }
  return out;
}
function packingClash(model, pose, fixedPoses, cell, sym, cutoff = 3.0) {
  const ref = moleculeCA(model, pose, cell);
  const others = [];
  sym.ops.forEach((op, k) => {
    const isId = op.R.every((v, i) => Math.abs(v - (i % 4 === 0 ? 1 : 0)) < 1e-6) && op.t.every((v) => Math.abs(v - Math.round(v)) < 1e-6);
    if (!isId) others.push(symCopy(ref, op));
    for (const fp of fixedPoses) others.push(symCopy(moleculeCA(model, fp, cell), op));
  });
  // hash espacial simples em coordenadas cartesianas
  const cut2 = cutoff * cutoff, O = cell.O;
  const nref = ref.length / 3;
  const pts = [];
  for (const arr of others) for (let i = 0; i < arr.length; i += 3) {
    const f = [arr[i] - Math.floor(arr[i]), arr[i + 1] - Math.floor(arr[i + 1]), arr[i + 2] - Math.floor(arr[i + 2])];
    pts.push(f);
  }
  let clash = 0;
  for (let i = 0; i < nref; i++) {
    const u = [ref[i * 3], ref[i * 3 + 1], ref[i * 3 + 2]];
    let hit = false;
    for (let j = 0; j < pts.length && !hit; j++) {
      const d0 = u[0] - pts[j][0], d1 = u[1] - pts[j][1], d2 = u[2] - pts[j][2];
      const r0 = d0 - Math.round(d0), r1 = d1 - Math.round(d1), r2 = d2 - Math.round(d2);
      const x = O[0] * r0 + O[1] * r1 + O[2] * r2, y = O[4] * r1 + O[5] * r2, z = O[8] * r2;
      if (x * x + y * y + z * z < cut2) hit = true;
    }
    if (hit) clash++;
  }
  return clash / nref;
}

function perturbPose(pose, axis, ang, dt, cell) {
  let q = pose.q, t = pose.t.slice();
  if (ang) q = matToQuat(M3.mul(axisRot(axis, ang), quatToMat(q)));
  if (dt) { const e = [0, 0, 0]; e[axis] = dt; const f = M3.vec(cell.M, e); t = [t[0] + f[0], t[1] + f[1], t[2] + f[2]]; }
  return { q, t };
}

async function refinePose(backend, model, refl, pose, ff, cell, opts = {}) {
  let cur = { q: pose.q.slice(), t: pose.t.slice() };
  let best = (await backend.poseScores(model, refl, [cur], ff))[0];
  const start = best;
  let ang = opts.ang0 || 1.5, dt = opts.dt0 || 0.6;
  const maxIter = opts.maxIter || 60;
  for (let it = 0; it < maxIter && ang > 0.04; it++) {
    const cand = [];
    for (let ax = 0; ax < 3; ax++) for (const s of [1, -1]) {
      cand.push(perturbPose(cur, ax, s * ang, 0, cell));
      cand.push(perturbPose(cur, ax, 0, s * dt, cell));
    }
    const sc = await backend.poseScores(model, refl, cand, ff);
    let bi = -1;
    for (let i = 0; i < sc.length; i++) if (sc[i] > best + 1e-6) { best = sc[i]; bi = i; }
    if (bi >= 0) cur = cand[bi]; else { ang /= 2; dt /= 2; }
    if (opts.tick) await opts.tick();
  }
  return { pose: cur, cc: best, cc0: start };
}

async function refineRotation(backend, grid, refl, q, score, step) {
  let cur = q, best = score, ang = step / 2;
  while (ang > step / 16) {
    const cand = [];
    for (let ax = 0; ax < 3; ax++) for (const s of [1, -1]) cand.push(matToQuat(M3.mul(axisRot(ax, s * ang), quatToMat(cur))));
    const sc = await backend.rotationScores(grid, refl, packQuats(cand));
    let bi = -1;
    for (let i = 0; i < sc.length; i++) if (sc[i] > best + 1e-7) { best = sc[i]; bi = i; }
    if (bi >= 0) cur = cand[bi]; else ang /= 2;
  }
  return { q: cur, score: best };
}

function nearestEquivalent(pose, ref, cell, sym) {
  // escolhe a cópia simétrica (com translação de rede) mais próxima da referência (montagem compacta)
  let best = null;
  const R = quatToMat(pose.q);
  sym.ops.forEach((op) => {
    const Sc = M3.mul(M3.mul(cell.O, op.R), cell.M);
    const t = M3.vec(op.R, pose.t).map((v, i) => v + op.t[i]);
    const d = t.map((v, i) => v - ref[i]);
    const L = d.map(Math.round);
    const tt = t.map((v, i) => v - L[i]);
    const c = M3.vec(cell.O, tt.map((v, i) => v - ref[i]));
    const dist = Math.hypot(c[0], c[1], c[2]);
    if (!best || dist < best.dist) best = { dist, pose: { q: matToQuat(M3.mul(Sc, R)), t: tt } };
  });
  return best.pose;
}

function matthews(cell, nOps, mass) {
  const rows = [];
  for (let n = 1; n <= 8; n++) {
    const vm = cell.volume / (nOps * mass * n);
    const solv = 1 - 1.23 / vm;
    if (solv < 0.15) break;
    rows.push({ n, vm, solvent: solv });
  }
  return rows;
}

const tick = () => new Promise((r) => setTimeout(r, 0));

// ------------------------------------------------------------------ alternative space groups (Phaser's SGALTERNATIVE ALL)
/* Screw axes come from systematic absences, which are often ambiguous (few axial reflections, weak or missing ones), and
 * enantiomorphs (P41/P43, P3121/P3221, …) give identical intensities. The rotation function depends only on the point
 * group, so after it the translation function is run in every space group with the same point group and lattice; the
 * best-scoring one is kept, exactly as Phaser does with SGALTERNATIVE SELECT ALL. */
const SG_TABLE = [
  [1, 'P 1', 'P', []], [3, 'P 1 2 1', 'P', ['-X,Y,-Z']], [4, 'P 1 21 1', 'P', ['-X,Y+1/2,-Z']], [5, 'C 1 2 1', 'C', ['-X,Y,-Z']],
  [16, 'P 2 2 2', 'P', ['-X,-Y,Z', '-X,Y,-Z']], [17, 'P 2 2 21', 'P', ['-X,-Y,Z+1/2', '-X,Y,-Z+1/2']], [18, 'P 21 21 2', 'P', ['-X,-Y,Z', '-X+1/2,Y+1/2,-Z']],
  [19, 'P 21 21 21', 'P', ['-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2']], [20, 'C 2 2 21', 'C', ['-X,-Y,Z+1/2', '-X,Y,-Z+1/2']], [21, 'C 2 2 2', 'C', ['-X,-Y,Z', '-X,Y,-Z']],
  [22, 'F 2 2 2', 'F', ['-X,-Y,Z', '-X,Y,-Z']], [23, 'I 2 2 2', 'I', ['-X,-Y,Z', '-X,Y,-Z']], [24, 'I 21 21 21', 'I', ['-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2']],
  [75, 'P 4', 'P', ['-Y,X,Z']], [76, 'P 41', 'P', ['-Y,X,Z+1/4']], [77, 'P 42', 'P', ['-Y,X,Z+1/2']], [78, 'P 43', 'P', ['-Y,X,Z+3/4']],
  [79, 'I 4', 'I', ['-Y,X,Z']], [80, 'I 41', 'I', ['-Y,X+1/2,Z+1/4']],
  [89, 'P 4 2 2', 'P', ['-Y,X,Z', '-X,Y,-Z']], [90, 'P 4 21 2', 'P', ['-Y+1/2,X+1/2,Z', '-X+1/2,Y+1/2,-Z']], [91, 'P 41 2 2', 'P', ['-Y,X,Z+1/4', '-X,Y,-Z']],
  [92, 'P 41 21 2', 'P', ['-Y+1/2,X+1/2,Z+1/4', '-X+1/2,Y+1/2,-Z+1/4']], [93, 'P 42 2 2', 'P', ['-Y,X,Z+1/2', '-X,Y,-Z']], [94, 'P 42 21 2', 'P', ['-Y+1/2,X+1/2,Z+1/2', '-X+1/2,Y+1/2,-Z+1/2']],
  [95, 'P 43 2 2', 'P', ['-Y,X,Z+3/4', '-X,Y,-Z']], [96, 'P 43 21 2', 'P', ['-Y+1/2,X+1/2,Z+3/4', '-X+1/2,Y+1/2,-Z+3/4']], [97, 'I 4 2 2', 'I', ['-Y,X,Z', '-X,Y,-Z']],
  [98, 'I 41 2 2', 'I', ['-Y,X+1/2,Z+1/4', '-X+1/2,Y,-Z+3/4']],
  [143, 'P 3', 'P', ['-Y,X-Y,Z']], [144, 'P 31', 'P', ['-Y,X-Y,Z+1/3']], [145, 'P 32', 'P', ['-Y,X-Y,Z+2/3']], [146, 'H 3', 'R', ['-Y,X-Y,Z']],
  [149, 'P 3 1 2', 'P', ['-Y,X-Y,Z', '-Y,-X,-Z']], [150, 'P 3 2 1', 'P', ['-Y,X-Y,Z', 'Y,X,-Z']], [151, 'P 31 1 2', 'P', ['-Y,X-Y,Z+1/3', '-Y,-X,-Z+2/3']],
  [152, 'P 31 2 1', 'P', ['-Y,X-Y,Z+1/3', 'Y,X,-Z']], [153, 'P 32 1 2', 'P', ['-Y,X-Y,Z+2/3', '-Y,-X,-Z+1/3']], [154, 'P 32 2 1', 'P', ['-Y,X-Y,Z+2/3', 'Y,X,-Z']],
  [155, 'H 3 2', 'R', ['-Y,X-Y,Z', 'Y,X,-Z']],
  [168, 'P 6', 'P', ['X-Y,X,Z']], [169, 'P 61', 'P', ['X-Y,X,Z+1/6']], [170, 'P 65', 'P', ['X-Y,X,Z+5/6']], [171, 'P 62', 'P', ['X-Y,X,Z+1/3']], [172, 'P 64', 'P', ['X-Y,X,Z+2/3']], [173, 'P 63', 'P', ['X-Y,X,Z+1/2']],
  [177, 'P 6 2 2', 'P', ['X-Y,X,Z', 'Y,X,-Z']], [178, 'P 61 2 2', 'P', ['X-Y,X,Z+1/6', 'Y,X,-Z+1/3']], [179, 'P 65 2 2', 'P', ['X-Y,X,Z+5/6', 'Y,X,-Z+2/3']],
  [180, 'P 62 2 2', 'P', ['X-Y,X,Z+1/3', 'Y,X,-Z+2/3']], [181, 'P 64 2 2', 'P', ['X-Y,X,Z+2/3', 'Y,X,-Z+1/3']], [182, 'P 63 2 2', 'P', ['X-Y,X,Z+1/2', 'Y,X,-Z']],
  [195, 'P 2 3', 'P', ['-X,-Y,Z', '-X,Y,-Z', 'Z,X,Y']], [196, 'F 2 3', 'F', ['-X,-Y,Z', '-X,Y,-Z', 'Z,X,Y']], [197, 'I 2 3', 'I', ['-X,-Y,Z', '-X,Y,-Z', 'Z,X,Y']],
  [198, 'P 21 3', 'P', ['-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2', 'Z,X,Y']], [199, 'I 21 3', 'I', ['-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2', 'Z,X,Y']],
  [207, 'P 4 3 2', 'P', ['-X,-Y,Z', '-X,Y,-Z', 'Z,X,Y', 'Y,X,-Z']], [208, 'P 42 3 2', 'P', ['-X,-Y,Z', '-X,Y,-Z', 'Z,X,Y', 'Y+1/2,X+1/2,-Z+1/2']],
  [209, 'F 4 3 2', 'F', ['-X,-Y,Z', '-X,Y,-Z', 'Z,X,Y', 'Y,X,-Z']], [210, 'F 41 3 2', 'F', ['-X,-Y+1/2,Z+1/2', '-X+1/2,Y+1/2,-Z', 'Z,X,Y', 'Y+3/4,X+1/4,-Z+3/4']],
  [211, 'I 4 3 2', 'I', ['-X,-Y,Z', '-X,Y,-Z', 'Z,X,Y', 'Y,X,-Z']], [212, 'P 43 3 2', 'P', ['-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2', 'Z,X,Y', 'Y+1/4,X+3/4,-Z+3/4']],
  [213, 'P 41 3 2', 'P', ['-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2', 'Z,X,Y', 'Y+3/4,X+1/4,-Z+1/4']], [214, 'I 41 3 2', 'I', ['-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2', 'Z,X,Y', 'Y+3/4,X+1/4,-Z+1/4']],
];
const CENT_T = { P: [[0, 0, 0]], C: [[0, 0, 0], [0.5, 0.5, 0]], I: [[0, 0, 0], [0.5, 0.5, 0.5]], F: [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]], R: [[0, 0, 0], [2 / 3, 1 / 3, 1 / 3], [1 / 3, 2 / 3, 2 / 3]] };
const frac1 = (v) => { let x = v - Math.floor(v); if (x > 1 - 1e-6) x = 0; return x; };
function opMul(a, b) { return { R: M3.mul(a.R, b.R), t: M3.vec(a.R, b.t).map((v, i) => frac1(v + a.t[i])) }; }
function opText(op) {
  const ax = ['X', 'Y', 'Z'];
  const fr = (v) => { const x = frac1(v); if (x < 1e-6) return ''; const d = [2, 3, 4, 6, 12].find((q) => Math.abs(x * q - Math.round(x * q)) < 1e-6) || 12; return '+' + Math.round(x * d) + '/' + d; };
  return [0, 1, 2].map((i) => { let s = ''; for (let j = 0; j < 3; j++) { const c = op.R[i * 3 + j]; if (c === 1) s += (s ? '+' : '') + ax[j]; else if (c === -1) s += '-' + ax[j]; } return s + fr(op.t[i]); }).join(',');
}
function groupOps(gens, lattice) {
  const key = (o) => o.R.join(',') + '|' + o.t.map((v) => Math.round(frac1(v) * 24) % 24).join(',');
  let ops = [{ R: [1, 0, 0, 0, 1, 0, 0, 0, 1], t: [0, 0, 0] }]; const seen = new Set([key(ops[0])]);
  const g = gens.map((s) => parseSymop(s));
  for (let grow = true; grow;) { grow = false; for (const a of ops.slice()) for (const b of g) { const c = opMul(b, a); const k = key(c); if (!seen.has(k)) { seen.add(k); ops.push(c); grow = true; } } }
  const full = []; for (const c of CENT_T[lattice]) for (const o of ops) full.push({ R: o.R, t: o.t.map((v, i) => frac1(v + c[i])) });
  return full;
}
// orthorhombic groups in their other axis settings (screw axes along a, b or c are all distinct candidates)
function permutedOps(ops, k) {
  const P = k === 1 ? [0, 0, 1, 1, 0, 0, 0, 1, 0] : [0, 1, 0, 0, 0, 1, 1, 0, 0]; // x'=z,y'=x,z'=y (and inverse)
  const Pi = M3.T(P);
  return ops.map((o) => ({ R: M3.mul(M3.mul(P, o.R), Pi).map((v) => Math.round(v)), t: M3.vec(P, o.t).map(frac1) }));
}
function orthoName(lattice, ops) {
  const screw = [0, 1, 2].map((ax) => ops.some((o) => { const d = [0, 1, 2].map((i) => o.R[i * 3 + ax]); const along = d[ax] === 1 && [0, 1, 2].every((i) => i === ax || o.R[i * 3 + i] === -1); return along && Math.abs(frac1(o.t[ax]) - 0.5) < 1e-6 && [0, 1, 2].every((i) => i === ax || true); }));
  return `${lattice} ${screw.map((s) => (s ? '21' : '2')).join(' ')}`;
}
function rotSetKey(ops) { return [...new Set(ops.map((o) => o.R.map((v) => Math.round(v)).join(',')))].sort().join(';'); }
function opSetKey(ops) { return ops.map((o) => o.R.map((v) => Math.round(v)).join(',') + '|' + o.t.map((v) => Math.round(frac1(v) * 24) % 24).join(',')).sort().join(';'); }
function spaceGroupAlternatives(ops, spgName) {
  const rk = rotSetKey(ops), n = ops.length, inKey = opSetKey(ops);
  const out = [], keys = new Set();
  for (const [num, name, lat, gens] of SG_TABLE) {
    const base = groupOps(gens, lat);
    const variants = [{ ops: base, name }];
    if (num >= 16 && num <= 24) for (const k of [1, 2]) variants.push({ ops: permutedOps(base, k), name: null });
    for (const v of variants) {
      if (v.ops.length !== n || rotSetKey(v.ops) !== rk) continue;
      const kk = opSetKey(v.ops); if (keys.has(kk)) continue; keys.add(kk);
      let nm = v.name || orthoName(lat, v.ops);
      if (num >= 16 && num <= 24 && !v.name) nm = orthoName(lat, v.ops);
      out.push({ number: num, name: nm, ops: v.ops.map(opText), input: kk === inKey });
    }
  }
  if (!out.some((s) => s.input)) out.unshift({ number: 0, name: spgName, ops: ops.map((o) => o.text || opText(o)), input: true });
  // the input group first, then its enantiomorph, then the rest
  return out.sort((a, b) => (b.input - a.input));
}
// the same MTZ with another space group of the same point group (header only: the reflections do not change)
function mtzWithSpaceGroup(mtz, sg) {
  return Object.assign({}, mtz, { symops: sg.ops.map((s) => parseSymop(s)), spgName: sg.name, spgNumber: sg.number || 0, syminf: undefined });
}
function mtzBufferWithSpaceGroup(buf, sg) {
  const u8 = new Uint8Array(buf.slice(0)); const dv = new DataView(u8.buffer);
  let le = (u8[8] >> 4) !== 1; let p = dv.getInt32(4, le); if (!(p > 20 && (p - 1) * 4 < u8.length)) { le = !le; p = dv.getInt32(4, le); }
  const h0 = (p - 1) * 4; const recs = []; let symStart = -1, nSym = 0, symiAt = -1, endAt = -1;
  for (let o = h0; o + 80 <= u8.length; o += 80) {
    const rec = String.fromCharCode(...u8.subarray(o, o + 80)); const key = rec.slice(0, 4).toUpperCase();
    if (key === 'SYMM') { if (symStart < 0) symStart = o; nSym++; }
    if (key === 'SYMI') symiAt = o;
    if (rec.trim() === 'END' || key === 'END ') { endAt = o; break; }
  }
  if (symStart < 0 || nSym !== sg.ops.length) throw new Error('cannot rewrite the MTZ symmetry header');
  const put = (o, s) => { s = (s + ' '.repeat(80)).slice(0, 80); for (let i = 0; i < 80; i++) u8[o + i] = s.charCodeAt(i) & 0xff; };
  sg.ops.forEach((s, i) => put(symStart + 80 * i, 'SYMM ' + s));
  if (symiAt >= 0) {
    const old = String.fromCharCode(...u8.subarray(symiAt, symiAt + 80));
    const f = old.slice(6).trim().split(/\s+/); const pgm = /'[^']*'\s*'([^']*)'/.exec(old);
    put(symiAt, `SYMINF ${String(f[0]).padStart(3)} ${String(f[1]).padStart(3)} ${f[2]} ${String(sg.number || 0).padStart(5)} '${sg.name}' '${pgm ? pgm[1] : 'PG1'}'`);
  }
  return u8.buffer;
}

// translation search for the first copy in one space group: best refined candidate
async function trySpaceGroup(sg, data, model, peaks, opts, backend, cell, rms, isCPU, log) {
  const ops = sg.ops.map((s) => parseSymop(s));
  const d2 = Object.assign({}, data, { ops, spgName: sg.name });
  const refl = prepareReflections(d2, { dlow: opts.dlow, dhigh: opts.dhigh, rms, maxRefl: opts.maxRefl || (isCPU ? 4000 : 0) });
  const reflRef = isCPU && refl.nr > 1500 ? prepareReflections(d2, { dlow: opts.dlow, dhigh: opts.dhigh, rms, maxRefl: 1500 }) : refl;
  const sym = refl.sym; const box = searchBox(sym, cell, opts.dhigh / (isCPU ? 2.5 : 3), true);
  const cands = [];
  const nP = Math.min(peaks.length, isCPU ? 3 : 6);
  for (let pi = 0; pi < nP; pi++) {
    const p = peaks[pi]; const c = await backend.modelSF(model, refl, p.q);
    const tf = await backend.translationScores(refl, c, null, box, null); const ts = stats(tf);
    for (const t of pickTranslationPeaks(tf, box, cell, 2, 3.0)) cands.push({ q: p.q, t: t.t, tfScore: t.score, tfz: (t.score - ts.mean) / ts.sd, rf: p });
    await tick();
  }
  for (const c of cands) c.clash = packingClash(model, c, [], cell, sym);
  let good = cands.filter((c) => c.clash <= 0.10); if (!good.length) good = cands.slice().sort((a, b) => a.clash - b.clash).slice(0, 2);
  good.sort((a, b) => b.tfz - a.tfz);
  let best = null;
  for (const c of good.slice(0, isCPU ? 1 : 2)) {
    const r = await refinePose(backend, model, reflRef, { q: c.q, t: c.t }, null, cell, { maxIter: isCPU ? 15 : 30, tick });
    const cc = reflRef === refl ? r.cc : (await backend.poseScores(model, refl, [r.pose], null))[0];
    if (!best || cc > best.cc) best = { cc, tfz: c.tfz, rfz: c.rf.z, clash: c.clash };
  }
  return Object.assign({ sg, data: d2, refl, reflRef, sym }, best || { cc: -1, tfz: 0, rfz: 0, clash: 1 });
}


// ------------------------------------------------------------------ pipeline principal
async function runMR(data, model, opts, backend, ui = {}) {
  data = Object.assign({}, data);
  const log = ui.log || (() => {});
  const stage = ui.stage || (() => {});
  const progress = ui.progress || (async () => {});
  const isCPU = backend.name === 'CPU';
  const t0 = Date.now();
  const elapsed = () => ((Date.now() - t0) / 1000).toFixed(1) + ' s';
  const rms = opts.rms != null ? opts.rms : chothiaLeskRms((opts.identity || 40) / 100);
  let refl = prepareReflections(data, { dlow: opts.dlow, dhigh: opts.dhigh, rms, maxRefl: opts.maxRefl || (isCPU ? 4000 : 0) });
  let { sym } = refl;
  const cell = data.cell;
  let reflRef = isCPU && refl.nr > 1500 ? prepareReflections(data, { dlow: opts.dlow, dhigh: opts.dhigh, rms, maxRefl: 1500 }) : refl;
  log(`Space group ${data.spgName} · ${sym.nOps} operators · cell ${cell.params.map((v) => v.toFixed(2)).join(' ')}`);
  log(`Reflections: ${refl.nr} used (${refl.nTotal} in ${refl.resRange[0].toFixed(1)}–${refl.resRange[1].toFixed(2)} Å) · expected model RMSD ${rms.toFixed(2)} Å`);
  log(`Model: ${model.natoms} atoms, ${model.nres} residues, radius ${model.radius.toFixed(1)} Å`);
  const mt = matthews(cell, sym.nOps, opts.mass || model.mass);
  log('Matthews: ' + mt.map((r) => `${r.n} cop${r.n > 1 ? 'ies' : 'y'} → Vm ${r.vm.toFixed(2)}, solvent ${(100 * r.solvent).toFixed(0)}%`).join(' · '));

  // --- função de rotação
  stage('Model intensity grid');
  const spec = gridSpec(model, opts.dhigh, isCPU ? 101 : 181);
  log(`|Fm|² grid: ${spec.n}³ points (Δq = ${spec.dq.toFixed(4)} Å⁻¹, oversampling ${spec.oversample.toFixed(2)})`);
  const grid = await backend.intensityGrid(model, spec, (f) => progress(0.12 * f));
  let step = opts.rotStep;
  if (!step) {
    step = 2 * Math.asin(Math.min(0.5, opts.dhigh / (4 * model.rmsRadius * 1.3))) / D2R;
    step = Math.max(isCPU ? 9 : 4, Math.min(12, step));
  }
  const rots = rotationsForStep(step);
  stage(`Rotation function (${rots.length.toLocaleString('en-US')} orientations)`);
  log(`Rotation function: ${step.toFixed(1)}° step, ${rots.length} orientations (super-Fibonacci sampling)`);
  const rf = await backend.rotationScores(grid, refl, packQuats(rots), (f) => progress(0.12 + 0.25 * f));
  const rfs = stats(rf);
  // histograma dos Z da função de rotação (para o gráfico da interface)
  const rfHist = { z0: -5, dz: 0.25, counts: new Array(80).fill(0) };
  for (let i = 0; i < rf.length; i++) { const b = Math.floor(((rf[i] - rfs.mean) / rfs.sd - rfHist.z0) / rfHist.dz); if (b >= 0 && b < 80) rfHist.counts[b]++; }
  const nRot = opts.nRotPeaks || (isCPU ? 5 : 10);
  const raw = pickRotationPeaks(rots, rf, sym, 2 * nRot, step * 1.5);
  for (const p of raw) { const r = await refineRotation(backend, grid, refl, p.q, p.score, step); p.q = r.q; p.score = r.score; p.R = quatToMat(r.q); }
  raw.sort((a, b) => b.score - a.score);
  // re-agrupa: picos vizinhos podem convergir para a mesma orientação
  let peaks = [];
  for (const p of raw) {
    if (peaks.length >= nRot) break;
    if (peaks.every((a) => sym.cart.every((Sc) => rotAngle(p.R, M3.mul(Sc, a.R)) > step))) peaks.push(p);
  }
  peaks.forEach((p) => { p.z = (p.score - rfs.mean) / rfs.sd; p.euler = matToEulerZYZ(p.R); });
  log(`RF: mean ${rfs.mean.toFixed(4)}, sd ${rfs.sd.toFixed(4)} · peaks: ` + peaks.map((p) => `Z=${p.z.toFixed(1)}`).join(', ') + ` · ${elapsed()}`);
  if (grid.gpu) grid.gpu.destroy();

  // --- alternative space groups of the same point group (screw axes and enantiomorphs), scored on the first copy
  let sgChoice = null, sgTests = null;
  const alts = opts.sgAlternatives === false ? [] : spaceGroupAlternatives(data.ops, data.spgName);
  if (alts.length > 1 && peaks.length) {
    stage(`Testing ${alts.length} space groups of the same point group`);
    log(`Alternative space groups (same point group, scored by the translation function of the first copy): ${alts.map((a) => a.name).join(', ')}`);
    sgTests = [];
    for (let i = 0; i < alts.length; i++) {
      stage(`Space group ${i + 1}/${alts.length}: ${alts[i].name}`);
      const r = await trySpaceGroup(alts[i], data, model, peaks, opts, backend, cell, rms, isCPU, log);
      sgTests.push(r);
      log(`   ${alts[i].name.padEnd(12)} TFZ ${r.tfz.toFixed(1).padStart(5)}  CC ${r.cc.toFixed(3)}  clashes ${(100 * r.clash).toFixed(0).padStart(3)}%${alts[i].input ? '   (space group of the data file)' : ''}`);
      await progress(0.37 + 0.08 * (i + 1) / alts.length);
    }
    const sgScore = (r) => r.cc - (r.clash > 0.10 ? 1 : 0); // a packing failure disqualifies a space group
    const ranked = sgTests.slice().sort((a, b) => sgScore(b) - sgScore(a));
    const win = ranked[0], inp = sgTests.find((r) => r.sg.input) || sgTests[0];
    const alt2 = ranked.find((r) => r !== inp);
    // switch only when the alternative is clearly better than the data file's group (ties keep the file's choice)
    if (win !== inp && sgScore(win) > sgScore(inp) + 0.02) {
      sgChoice = { name: win.sg.name, number: win.sg.number, ops: win.sg.ops, from: data.spgName };
      log(`Space group: ${win.sg.name} (CC ${win.cc.toFixed(3)}, TFZ ${win.tfz.toFixed(1)}) instead of ${data.spgName} from the data file (CC ${inp.cc.toFixed(3)}, TFZ ${inp.tfz.toFixed(1)}). The data are unchanged; the output model, phased MTZ and refinement use ${win.sg.name}.`);
      data = win.data; refl = win.refl; reflRef = win.reflRef; sym = win.sym;
    } else log(`Space group: ${data.spgName}, as in the data file${alt2 ? ` (best alternative ${alt2.sg.name}, CC ${alt2.cc.toFixed(3)})` : ''}.`);
  }

  // --- funções de translação e posicionamento das cópias
  const nCopies = opts.copies || 1;
  const placed = [];
  const solutions = [];
  const spacing = opts.dhigh / (isCPU ? 2.5 : 3);
  const tfPerRot = opts.nTransPeaks || 3;
  let lastTF = null, stoppedAt = null;
  for (let copy = 0; copy < nCopies; copy++) {
    const ff = placed.length ? await fixedF(backend, model, refl, placed.map((p) => p.pose)) : null;
    const ccFixed = ff ? ccOfF(ff, refl) : 0;
    const cands = [];
    const box = searchBox(sym, cell, spacing, copy === 0);
    log(`Copy ${copy + 1}: translation search on ${box.count.join('×')} points` + (copy === 0 ? ` (range per axis: ${box.frac.map((f) => (f ? (f === 1 ? '1' : '1/' + Math.round(1 / f)) : 'polar')).join(', ')})` : ' (whole cell)'));
    for (let pi = 0; pi < peaks.length; pi++) {
      const p = peaks[pi];
      stage(`Copy ${copy + 1}/${nCopies} · translation for rotation ${pi + 1}/${peaks.length}`);
      const c = await backend.modelSF(model, refl, p.q);
      if (sym.nOps === 1 && copy === 0) {
        cands.push({ q: p.q, t: [0, 0, 0], tfScore: 0, tfz: 0, rf: p, tfGrid: null });
        continue;
      }
      const base = 0.37 + 0.45 * (copy + pi / peaks.length) / nCopies;
      const tf = await backend.translationScores(refl, c, ff, box, (f) => progress(base + 0.45 / nCopies / peaks.length * f));
      const ts = stats(tf);
      const tp = pickTranslationPeaks(tf, box, cell, tfPerRot, 3.0);
      for (const t of tp) cands.push({ q: p.q, t: t.t, tfScore: t.score, tfz: (t.score - ts.mean) / ts.sd, rf: p, tfGrid: { data: tf, box, mean: ts.mean, sd: ts.sd } });
      await tick();
    }
    // empacotamento
    for (const cnd of cands) cnd.clash = packingClash(model, cnd, placed.map((p) => p.pose), cell, sym);
    const maxClash = opts.maxClash != null ? opts.maxClash : 0.10;
    let good = cands.filter((c) => c.clash <= maxClash);
    if (!good.length && copy > 0) {
      /* No position for this copy packs against the copies already placed. The strongest candidates are then almost
       * always the previous copy again (same rotation, same translation, 100% of the CA clashing): the translation
       * function rewards doubling what is already in the cell. Placing it would give a model with two chains on top of
       * each other and a barely higher CC, so the search stops here: the asymmetric unit holds fewer copies than asked. */
      const b = cands.slice().sort((a, c) => c.tfz - a.tfz)[0];
      if (opts.verbose) for (const c of cands) log(`   candidate  RFZ ${c.rf.z.toFixed(1).padStart(5)}  TFZ ${c.tfz.toFixed(1).padStart(5)}  CC ${c.tfScore.toFixed(3)}  clashes ${(100 * c.clash).toFixed(0).padStart(3)}%  t = (${c.t.map((v) => v.toFixed(3)).join(', ')})`);
      log(`Copy ${copy + 1}: no position packs against the ${copy} cop${copy > 1 ? 'ies' : 'y'} already placed (best candidate TFZ ${b ? b.tfz.toFixed(1) : '—'} with ${b ? (100 * b.clash).toFixed(0) : '—'}% of its CA atoms clashing). The asymmetric unit most likely holds ${copy} cop${copy > 1 ? 'ies' : 'y'} of this search model; stopping here.`);
      stoppedAt = copy;
      break;
    }
    if (!good.length) { log(`Copy ${copy + 1}: every candidate failed the packing test; keeping the three with fewest clashes.`); good = cands.slice().sort((a, b) => a.clash - b.clash).slice(0, 3); }
    good.sort((a, b) => (b.tfz - a.tfz) || (b.tfScore - a.tfScore));
    // first copy only: a candidate with a much stronger signal than all accepted ones but rejected by the packing test is
    // refined anyway, with a warning (long loops or flexible termini of the model can clash with a symmetry mate)
    const bestGood = good.length ? good[0].tfz : 0;
    const strongRejected = copy > 0 ? [] : cands.filter((c) => c.clash > maxClash && c.tfz >= 8 && c.tfz > 1.5 * bestGood).sort((a, b) => b.tfz - a.tfz);
    if (strongRejected.length) {
      const c = strongRejected[0];
      log(`Warning: a candidate with TFZ ${c.tfz.toFixed(1)} has ${(100 * c.clash).toFixed(0)}% of CA atoms clashing; refining it anyway. Consider trimming loops or flexible regions of the model.`);
      good.unshift(c);
    }
    if (opts.verbose) for (const c of cands) log(`   candidate  RFZ ${c.rf.z.toFixed(1).padStart(5)}  TFZ ${c.tfz.toFixed(1).padStart(5)}  CC ${c.tfScore.toFixed(3)}  clashes ${(100 * c.clash).toFixed(0).padStart(3)}%  t = (${c.t.map((v) => v.toFixed(3)).join(', ')})`);
    const toRefine = good.slice(0, opts.nRefine || (isCPU ? 3 : 6));
    stage(`Copy ${copy + 1}/${nCopies} · rigid-body refinement`);
    for (const cnd of toRefine) {
      const ffr = placed.length && reflRef !== refl ? await fixedF(backend, model, reflRef, placed.map((p) => p.pose)) : ff;
      const r = await refinePose(backend, model, reflRef, { q: cnd.q, t: cnd.t }, ffr, cell, { maxIter: isCPU ? 25 : 60, tick });
      cnd.refined = r.pose;
      cnd.cc = reflRef === refl ? r.cc : (await backend.poseScores(model, refl, [r.pose], ff))[0];
      cnd.clashRef = packingClash(model, r.pose, placed.map((p) => p.pose), cell, sym);
    }
    toRefine.sort((a, b) => b.cc - a.cc);
    const best = toRefine[0];
    if (copy > 0 && best.clashRef > Math.max(0.25, 2 * maxClash)) {
      // after rigid-body refinement the chosen pose still sits on a placed copy or a symmetry mate: not a solution
      log(`Copy ${copy + 1}: the best refined pose (TFZ ${best.tfz.toFixed(1)}, CC ${ccFixed.toFixed(3)} → ${best.cc.toFixed(3)}) has ${(100 * best.clashRef).toFixed(0)}% of its CA atoms clashing; rejected. The asymmetric unit most likely holds ${copy} cop${copy > 1 ? 'ies' : 'y'} of this search model; stopping here.`);
      stoppedAt = copy;
      break;
    }
    const pose = placed.length ? nearestEquivalent(best.refined, placed[0].pose.t, cell, sym) : { q: best.refined.q, t: best.refined.t.map((v) => v - Math.floor(v)) };
    const sol = {
      copy: copy + 1, pose, rfz: best.rf.z, rfScore: best.rf.score, tfz: best.tfz, tfScore: best.tfScore,
      cc: best.cc, ccFixed, clash: best.clashRef, euler: matToEulerZYZ(quatToMat(pose.q)),
      alternatives: toRefine.slice(1).map((c) => ({ cc: c.cc, tfz: c.tfz, rfz: c.rf.z })),
    };
    sol.verdict = verdict(sol, copy, sym);
    placed.push(sol);
    solutions.push(sol);
    lastTF = best.tfGrid ? { ...best.tfGrid, peak: best.t } : null;
    log(`Copy ${copy + 1}: RFZ ${sol.rfz.toFixed(1)} · TFZ ${sol.tfz.toFixed(1)} · CC ${ccFixed.toFixed(3)} → ${sol.cc.toFixed(3)} · clashes ${(100 * sol.clash).toFixed(1)}% · ${sol.verdict.label} · ${elapsed()}`);
    await tick();
  }

  // --- refinamento conjunto final
  if (placed.length > 1) {
    stage('Joint refinement of all copies');
    for (let i = 0; i < placed.length; i++) {
      const others = placed.filter((_, j) => j !== i).map((p) => p.pose);
      const ff = await fixedF(backend, model, reflRef, others);
      const r = await refinePose(backend, model, reflRef, placed[i].pose, ff, cell, { ang0: 0.5, dt0: 0.2, maxIter: isCPU ? 10 : 30, tick });
      placed[i].pose = r.pose;
    }
  }
  const ffAll = await fixedF(backend, model, refl, placed.map((p) => p.pose));
  const ccFinal = ccOfF(ffAll, refl);
  progress(1);
  log(`Final CC (all copies): ${ccFinal.toFixed(3)} · total time ${elapsed()} · ${backend.name} backend`);
  const pdb = writePDB(model, placed.map((p) => p.pose), cell, data.spgName, [
    'Sextant MR beta ' + MR_VERSION + ' (Echo Life Sciences) - molecular replacement',
    `final CC ${ccFinal.toFixed(3)}; ` + placed.map((p) => `copy ${p.copy}: RFZ ${p.rfz.toFixed(1)} TFZ ${p.tfz.toFixed(1)}`).join('; '),
  ]);
  return {
    sg: sgChoice, sgTests: sgTests ? sgTests.map((r) => ({ name: r.sg.name, number: r.sg.number, cc: r.cc, tfz: r.tfz, rfz: r.rfz, clash: r.clash, input: !!r.sg.input })) : null, spgName: data.spgName,
    solutions, ccFinal, pdb, lastTF, copiesAsked: nCopies, stoppedAt, rotationPeaks: peaks.map((p) => ({ z: p.z, score: p.score, euler: p.euler })),
    rfStats: rfs, rfHist, refl: { nr: refl.nr, res: refl.resRange }, rms, matthews: mt, step, nRot: rots.length, time: (Date.now() - t0) / 1000,
  };
}

function verdict(sol, copy, sym) {
  if (sym.nOps === 1 && copy === 0) {
    return sol.rfz > 5 ? { level: 2, label: 'probable (P1: only the rotation is informative)' } : { level: 0, label: 'uncertain (P1)' };
  }
  if (sol.clash > 0.25) return { level: 0, label: `rejected by packing (${(100 * sol.clash).toFixed(0)}% of CA clashing)` };
  if (sol.tfz >= 8 && sol.clash <= 0.05) return { level: 3, label: 'clear solution' };
  if (sol.tfz >= 8 && sol.clash <= 0.10) return { level: 2, label: 'probable (some clashes)' };
  if (sol.tfz >= 6 && sol.clash <= 0.10) return { level: 2, label: 'probable' };
  if (sol.tfz >= 6) return { level: 1, label: `possible (${(100 * sol.clash).toFixed(0)}% of CA clashing)` };
  if (sol.tfz >= 5) return { level: 1, label: 'possible' };
  return { level: 0, label: 'uncertain' };
}

// ------------------------------------------------------------------ dados sintéticos (demo e testes)
function syntheticProtein(seed = 7) {
  const rng = mulberry32(seed);
  const helices = [
    [0, 0, 0, 0.1, 0.05, 1, 22], [10, 1.5, 2, -0.15, 0.1, -1, 18], [-9.5, 3, -1, 0.2, -0.1, 1, 20],
    [2, 10, 3, 0.05, 0.25, -1, 16], [-3, -10, 1, -0.2, 0.0, 1, 24], [9, -8.5, -4, 0.1, -0.2, -1, 14],
    [-7, 9, 8, 0.3, 0.1, 1, 12], [16, 9, -2, -0.1, 0.3, 1, 10],
  ];
  const resNames = ['ALA', 'SER', 'VAL', 'LEU', 'ILE', 'PHE', 'LYS', 'GLU', 'ARG', 'TYR'];
  const atoms = [];
  let resSeq = 1;
  const addRes = (bb, cbDir) => {
    const nSide = Math.floor(rng() * 6);
    const rn = resNames[Math.min(9, nSide + Math.floor(rng() * 4))];
    const names = ['N', 'CA', 'C', 'O'];
    names.forEach((nm, i) => atoms.push({ name: nm, resName: rn, chain: 'A', resSeq, x: bb[i][0], y: bb[i][1], z: bb[i][2], element: nm[0], b: 20, occ: 1, het: false, altLoc: ' ', iCode: ' ' }));
    let p = bb[1].map((v, i) => v + 1.53 * cbDir[i]);
    atoms.push({ name: 'CB', resName: rn, chain: 'A', resSeq, x: p[0], y: p[1], z: p[2], element: 'C', b: 25, occ: 1, het: false, altLoc: ' ', iCode: ' ' });
    const sideNames = ['CG', 'CD', 'CE', 'CZ', 'NH'];
    for (let s = 0; s < nSide; s++) {
      const d = cbDir.map((v) => v + 0.6 * gauss(rng));
      const n = Math.hypot(...d);
      p = p.map((v, i) => v + 1.5 * d[i] / n);
      const el = s === nSide - 1 && rng() < 0.4 ? (rng() < 0.5 ? 'O' : 'N') : 'C';
      atoms.push({ name: el === 'C' ? sideNames[s] : el + 'Z', resName: rn, chain: 'A', resSeq, x: p[0], y: p[1], z: p[2], element: el, b: 30, occ: 1, het: false, altLoc: ' ', iCode: ' ' });
    }
    resSeq++;
  };
  let prevEnd = null;
  for (const [cx, cy, cz, tx, ty, dir, len] of helices) {
    // eixo da hélice
    let ax = [tx, ty, dir]; const an = Math.hypot(...ax); ax = ax.map((v) => v / an);
    let u = Math.abs(ax[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
    const dot = u[0] * ax[0] + u[1] * ax[1] + u[2] * ax[2];
    u = u.map((v, i) => v - dot * ax[i]); const un = Math.hypot(...u); u = u.map((v) => v / un);
    const vv = [ax[1] * u[2] - ax[2] * u[1], ax[2] * u[0] - ax[0] * u[2], ax[0] * u[1] - ax[1] * u[0]];
    const start = [cx, cy, cz].map((v, i) => v - ax[i] * len * 0.75);
    const pos = (r, th, z) => start.map((s, i) => s + r * Math.cos(th) * u[i] + r * Math.sin(th) * vv[i] + z * ax[i]);
    const hstart = pos(2.3, 0, 0);
    if (prevEnd) { // alça
      const nl = Math.max(2, Math.round(Math.hypot(...hstart.map((v, i) => v - prevEnd[i])) / 3.3));
      const bulge = [gauss(rng), gauss(rng), gauss(rng)].map((v) => v * 3);
      for (let k = 1; k < nl; k++) {
        const f = k / nl, s = Math.sin(Math.PI * f);
        const ca = prevEnd.map((v, i) => v + (hstart[i] - v) * f + bulge[i] * s);
        const jit = () => ca.map((v) => v + 1.2 * gauss(rng));
        addRes([jit(), ca, jit(), jit()], [gauss(rng), gauss(rng), gauss(rng)].map((v) => v / 1.7));
      }
    }
    for (let i = 0; i < len; i++) {
      const th = i * 100 * D2R, z = i * 1.5;
      const bb = [pos(1.55, th - 28 * D2R, z - 0.84), pos(2.3, th, z), pos(1.67, th + 28 * D2R, z + 0.8), pos(1.95, th + 40 * D2R, z + 1.9)];
      const out = pos(1, th, z).map((v, k) => v - start[k] - z * ax[k]);
      addRes(bb, out.map((v, k) => 0.85 * v - 0.35 * ax[k]));
    }
    prevEnd = pos(2.3, (len - 1) * 100 * D2R, (len - 1) * 1.5);
  }
  atoms.forEach((a, i) => { a.serial = i + 1; a.rawName = null; });
  return atoms;
}

function perturbModel(atoms, seed, opts = {}) {
  // cria um "modelo homólogo": deslocamentos por segmento, ruído atômico, cadeias laterais trocadas e uma alça removida
  const rng = mulberry32(seed);
  const segLen = 20, noise = opts.noise != null ? opts.noise : 0.45, segShift = opts.segShift != null ? opts.segShift : 0.6;
  const shifts = new Map();
  const out = [];
  const nres = atoms[atoms.length - 1].resSeq;
  const delStart = Math.floor(nres * 0.55), delLen = opts.deleteLoop != null ? opts.deleteLoop : 8;
  for (const a of atoms) {
    if (a.resSeq >= delStart && a.resSeq < delStart + delLen) continue;
    const seg = Math.floor(a.resSeq / segLen);
    if (!shifts.has(seg)) shifts.set(seg, [gauss(rng), gauss(rng), gauss(rng)].map((v) => v * segShift / Math.sqrt(3)));
    const s = shifts.get(seg);
    const side = !BACKBONE.has(a.name);
    if (side && rng() < (opts.dropSide != null ? opts.dropSide : 0.4)) continue;
    const nz = side ? noise * 2 : noise;
    out.push({ ...a, x: a.x + s[0] + nz * gauss(rng) / Math.sqrt(3), y: a.y + s[1] + nz * gauss(rng) / Math.sqrt(3), z: a.z + s[2] + nz * gauss(rng) / Math.sqrt(3) });
  }
  return out;
}

function transformAtoms(atoms, R, T) {
  return atoms.map((a) => { const v = M3.vec(R, [a.x, a.y, a.z]); return { ...a, x: v[0] + T[0], y: v[1] + T[1], z: v[2] + T[2] }; });
}

function enumerateAsu(cell, ops, dmin) {
  const sym = symmetryInfo(ops.map((s) => (typeof s === 'string' ? parseSymop(s) : s)), cell);
  const MT = M3.T(cell.M);
  const hmax = cell.params.slice(0, 3).map((L) => Math.ceil(L / dmin) + 1);
  const s2max = 1 / (dmin * dmin);
  const out = [];
  const key = (h) => h[0] * 1e6 + h[1] * 1e3 + h[2];
  for (let h = -hmax[0]; h <= hmax[0]; h++) for (let k = -hmax[1]; k <= hmax[1]; k++) for (let l = -hmax[2]; l <= hmax[2]; l++) {
    if (!h && !k && !l) continue;
    const q = M3.vec(MT, [h, k, l]);
    if (q[0] * q[0] + q[1] * q[1] + q[2] * q[2] > s2max) continue;
    // representante canônico: maior chave entre os equivalentes (incluindo Friedel)
    let best = -Infinity;
    for (const op of sym.uniq) {
      const S = op.R;
      const e = [S[0] * h + S[3] * k + S[6] * l, S[1] * h + S[4] * k + S[7] * l, S[2] * h + S[5] * k + S[8] * l].map(Math.round);
      best = Math.max(best, key(e), key(e.map((v) => -v)));
    }
    if (best === key([h, k, l])) out.push([h, k, l]);
  }
  return out;
}

function simulateData({ cellParams, ops, spgName, atomsList, dmin, B = 30, noise = 0.08, seed = 11 }) {
  const cell = makeCell(cellParams);
  const sops = ops.map(parseSymop);
  const rng = mulberry32(seed);
  const hkls = enumerateAsu(cell, sops, dmin);
  const MT = M3.T(cell.M);
  const frac = [];
  for (const atoms of atomsList) for (const a of atoms) {
    const f = M3.vec(cell.M, [a.x, a.y, a.z]);
    frac.push([f[0], f[1], f[2], ELEMENT_Z[a.element] || 6]);
  }
  const symAtoms = [];
  for (const op of sops) for (const f of frac) {
    const v = M3.vec(op.R, f);
    symAtoms.push(v[0] + op.t[0], v[1] + op.t[1], v[2] + op.t[2], f[3]);
  }
  const nA = symAtoms.length / 4;
  const H = [], K = [], L = [], Fo = [], Sg = [];
  for (const h of hkls) {
    const q = M3.vec(MT, h);
    const s2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2];
    // fator de espalhamento aproximado: Z·exp(-(B+form)s²/4) com "forma" ~ 10 Å²
    const fs = Math.exp(-(B + 10) * s2 / 4);
    let re = 0, im = 0;
    for (let i = 0; i < nA; i++) {
      const ph = TAU * (h[0] * symAtoms[i * 4] + h[1] * symAtoms[i * 4 + 1] + h[2] * symAtoms[i * 4 + 2]);
      re += symAtoms[i * 4 + 3] * Math.cos(ph); im += symAtoms[i * 4 + 3] * Math.sin(ph);
    }
    let I = (re * re + im * im) * fs * fs;
    if (I < 1e-6) continue; // ausências sistemáticas
    const sig = noise * I + 0.02 * Math.sqrt(I) + 1;
    I = Math.max(0, I + sig * gauss(rng));
    H.push(h[0]); K.push(h[1]); L.push(h[2]);
    Fo.push(Math.sqrt(I)); Sg.push(sig / (2 * Math.sqrt(I) + 1e-3));
  }
  return writeMTZ({
    cell: cellParams, symops: ops, spgName, spgNumber: 0, title: 'Sextant MR demo',
    columns: [
      { label: 'H', type: 'H', data: Float32Array.from(H) }, { label: 'K', type: 'H', data: Float32Array.from(K) },
      { label: 'L', type: 'H', data: Float32Array.from(L) }, { label: 'FP', type: 'F', data: Float32Array.from(Fo) },
      { label: 'SIGFP', type: 'Q', data: Float32Array.from(Sg) },
    ],
  });
}

const SPACEGROUPS = {
  'P 21 21 21': ['X,Y,Z', '-X+1/2,-Y,Z+1/2', '-X,Y+1/2,-Z+1/2', 'X+1/2,-Y+1/2,-Z'],
  'P 1 21 1': ['X,Y,Z', '-X,Y+1/2,-Z'],
  'P 31 2 1': ['X,Y,Z', '-Y,X-Y,Z+1/3', '-X+Y,-X,Z+2/3', 'Y,X,-Z', 'X-Y,-Y,-Z+2/3', '-X,-X+Y,-Z+1/3'],
  'C 1 2 1': ['X,Y,Z', '-X,Y,-Z', 'X+1/2,Y+1/2,Z', '-X+1/2,Y+1/2,-Z'],
};

function pdbText(atoms, cellParams, spg) {
  const model = { atoms, xyzw: new Float32Array(atoms.length * 4) };
  atoms.forEach((a, i) => model.xyzw.set([a.x, a.y, a.z, 1], i * 4));
  const pdb = writePDB(model, [{ q: [1, 0, 0, 0], t: [0, 0, 0] }], makeCell(cellParams || [1, 1, 1, 90, 90, 90]), spg || 'P 1', ['synthetic search model (Sextant MR demo)'])
    .split('\n').filter((l) => !l.startsWith('CRYST1') && !l.startsWith('SCALE')).join('\n');
  return 'COMPND    MOL_ID: 1;\nCOMPND   2 MOLECULE: SYNTHETIC HELICAL PROTEIN (HOMOLOG);\nCOMPND   3 CHAIN: A;\n' + pdb;
}

// ligand for the demo crystal: two fused six-membered rings with a carboxylate and an amide arm (17 heavy atoms),
// placed in the most buried empty pocket of the synthetic protein
function demoLigand(protein, rng) {
  const tpl = [];
  const hex = (cx, cy) => Array.from({ length: 6 }, (_, i) => [cx + 1.39 * Math.cos(Math.PI / 6 + i * Math.PI / 3), cy + 1.39 * Math.sin(Math.PI / 6 + i * Math.PI / 3), 0]);
  const r1 = hex(0, 0), r2 = hex(2.41, 0);
  r1.forEach((p) => tpl.push(['C', p])); [r2[0], r2[1], r2[4], r2[5]].forEach((p) => tpl.push(['C', p]));
  tpl[2][0] = 'N';
  tpl.push(['C', [-2.6, 0.75, 0]], ['O', [-3.3, 1.8, 0]], ['O', [-3.2, -0.3, 0]]);
  tpl.push(['C', [4.8, 1.4, 0]], ['N', [6.1, 0.8, 0]], ['C', [7.3, 1.6, 0]], ['O', [4.7, 2.6, 0]]);
  const P = protein.map((a) => [a.x, a.y, a.z]);
  const mn = [0, 1, 2].map((d) => Math.min(...P.map((p) => p[d]))), mx = [0, 1, 2].map((d) => Math.max(...P.map((p) => p[d])));
  const cands = [];
  for (let x = mn[0]; x <= mx[0]; x += 1.5) for (let y = mn[1]; y <= mx[1]; y += 1.5) for (let z = mn[2]; z <= mx[2]; z += 1.5) {
    let dmin = 1e9, nb = 0;
    for (const p of P) { const d2 = (p[0] - x) ** 2 + (p[1] - y) ** 2 + (p[2] - z) ** 2; if (d2 < dmin) dmin = d2; if (d2 < 100) nb++; }
    if (dmin > 16) cands.push({ c: [x, y, z], nb });
  }
  cands.sort((a, b) => b.nb - a.nb);
  let best = null;
  for (const cd of cands.slice(0, 60)) for (let t = 0; t < 40; t++) {
    const R = quatToMat(randomQuat(rng));
    const at = tpl.map(([el, q]) => { const v = M3.vec(R, [q[0] - 2.2, q[1] - 0.6, q[2]]); return [el, [v[0] + cd.c[0], v[1] + cd.c[1], v[2] + cd.c[2]]]; });
    let ok = true, nb = 0;
    for (const [, q] of at) for (const p of P) { const d2 = (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 + (p[2] - q[2]) ** 2; if (d2 < 3.2 * 3.2) { ok = false; break; } if (d2 < 36) nb++; }
    if (ok && (!best || nb > best.nb)) best = { at, nb };
    if (!ok) continue;
  }
  if (!best) return [];
  return best.at.map(([el, q], i) => ({ name: el + (i + 1), resName: 'LIG', chain: 'A', resSeq: 301, x: q[0], y: q[1], z: q[2], element: el, b: 25, occ: 1, het: true, altLoc: ' ', iCode: ' ' }));
}

function makeDemo(seed = 3) {
  // alvo: P 21 21 21, 1 cópia; modelo de busca: homólogo perturbado em orientação/posição arbitrárias
  const rng = mulberry32(seed);
  const truth = syntheticProtein(5);
  const cellParams = [61.3, 72.8, 84.1, 90, 90, 90];
  const R0 = quatToMat(randomQuat(rng));
  const T0 = [0.31 * 61.3, 0.62 * 72.8, 0.17 * 84.1];
  const ligand = demoLigand(truth, mulberry32(77));
  const target = transformAtoms(truth.concat(ligand), R0, T0);
  const mtz = simulateData({ cellParams, ops: SPACEGROUPS['P 21 21 21'], spgName: 'P 21 21 21', atomsList: [target], dmin: 2.8, seed: 21 });
  const homolog = perturbModel(truth, 9, { dropSide: 0.15, deleteLoop: 0 });
  const search = transformAtoms(homolog, quatToMat(randomQuat(rng)), [12, -7, 30]);
  return { mtz, pdb: pdbText(search) };
}

// ------------------------------------------------------------------ sequências: massa, identidade
const AA3 = { ALA: 'A', ARG: 'R', ASN: 'N', ASP: 'D', CYS: 'C', GLN: 'Q', GLU: 'E', GLY: 'G', HIS: 'H', ILE: 'I', LEU: 'L', LYS: 'K', MET: 'M', MSE: 'M', PHE: 'F', PRO: 'P', SER: 'S', THR: 'T', TRP: 'W', TYR: 'Y', VAL: 'V', SEC: 'U', PYL: 'O' };
const AA_MASS = { A: 71.0788, R: 156.1875, N: 114.1038, D: 115.0886, C: 103.1388, E: 129.1155, Q: 128.1307, G: 57.0519, H: 137.1411, I: 113.1594, L: 113.1594, K: 128.1741, M: 131.1926, F: 147.1766, P: 97.1167, S: 87.0782, T: 101.1051, W: 186.2132, Y: 163.176, V: 99.1326, U: 150.0388, O: 237.3018 };
function parseSequences(text) { // FASTA (one or more records) or a bare sequence; returns [{name, seq}]
  const out = []; let cur = null;
  for (const raw of String(text).split(/\r?\n/)) {
    const line = raw.trim(); if (!line || line.startsWith(';')) continue;
    if (line.startsWith('>')) { cur = { name: line.slice(1).trim() || 'sequence ' + (out.length + 1), seq: '' }; out.push(cur); continue; }
    if (!cur) { cur = { name: 'sequence', seq: '' }; out.push(cur); }
    cur.seq += line.toUpperCase().replace(/[^A-Z]/g, '');
  }
  return out.filter((r) => r.seq.length);
}
function looksLikeNucleotide(seq) { const n = (seq.match(/[ACGTUN]/g) || []).length; return seq.length > 20 && n / seq.length > 0.9; }
function proteinMass(seq) { let m = 18.015; for (const c of seq) m += AA_MASS[c] || 110; return m; }
function modelChainSequences(atoms, chains) { // one-letter sequence per chain from residues with CA
  const by = new Map(), seen = new Set();
  for (const a of atoms) {
    if (chains && !chains.includes(a.chain)) continue;
    if (a.name !== 'CA' || (a.het && a.resName !== 'MSE')) continue;
    const key = a.chain + '|' + a.resSeq + '|' + (a.iCode || ' ');
    if (seen.has(key)) continue; seen.add(key);
    if (!by.has(a.chain)) by.set(a.chain, '');
    by.set(a.chain, by.get(a.chain) + (AA3[a.resName] || 'X'));
  }
  return Array.from(by, ([chain, seq]) => ({ chain, seq }));
}
const B62_ORDER = 'ARNDCQEGHILKMFPSTWYVBZX';
const B62 = [
  [4, -1, -2, -2, 0, -1, -1, 0, -2, -1, -1, -1, -1, -2, -1, 1, 0, -3, -2, 0, -2, -1, 0], [-1, 5, 0, -2, -3, 1, 0, -2, 0, -3, -2, 2, -1, -3, -2, -1, -1, -3, -2, -3, -1, 0, -1],
  [-2, 0, 6, 1, -3, 0, 0, 0, 1, -3, -3, 0, -2, -3, -2, 1, 0, -4, -2, -3, 3, 0, -1], [-2, -2, 1, 6, -3, 0, 2, -1, -1, -3, -4, -1, -3, -3, -1, 0, -1, -4, -3, -3, 4, 1, -1],
  [0, -3, -3, -3, 9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1, -3, -3, -2], [-1, 1, 0, 0, -3, 5, 2, -2, 0, -3, -2, 1, 0, -3, -1, 0, -1, -2, -1, -2, 0, 3, -1],
  [-1, 0, 0, 2, -4, 2, 5, -2, 0, -3, -3, 1, -2, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1], [0, -2, 0, -1, -3, -2, -2, 6, -2, -4, -4, -2, -3, -3, -2, 0, -2, -2, -3, -3, -1, -2, -1],
  [-2, 0, 1, -1, -3, 0, 0, -2, 8, -3, -3, -1, -2, -1, -2, -1, -2, -2, 2, -3, 0, 0, -1], [-1, -3, -3, -3, -1, -3, -3, -4, -3, 4, 2, -3, 1, 0, -3, -2, -1, -3, -1, 3, -3, -3, -1],
  [-1, -2, -3, -4, -1, -2, -3, -4, -3, 2, 4, -2, 2, 0, -3, -2, -1, -2, -1, 1, -4, -3, -1], [-1, 2, 0, -1, -3, 1, 1, -2, -1, -3, -2, 5, -1, -3, -1, 0, -1, -3, -2, -2, 0, 1, -1],
  [-1, -1, -2, -3, -1, 0, -2, -3, -2, 1, 2, -1, 5, 0, -2, -1, -1, -1, -1, 1, -3, -1, -1], [-2, -3, -3, -3, -2, -3, -3, -3, -1, 0, 0, -3, 0, 6, -4, -2, -2, 1, 3, -1, -3, -3, -1],
  [-1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4, 7, -1, -1, -4, -3, -2, -2, -1, -2], [1, -1, 1, 0, -1, 0, 0, 0, -1, -2, -2, 0, -1, -2, -1, 4, 1, -3, -2, -2, 0, 0, 0],
  [0, -1, 0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1, 1, 5, -2, -2, 0, -1, -1, 0], [-3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1, 1, -4, -3, -2, 11, 2, -3, -4, -3, -2],
  [-2, -2, -2, -3, -2, -1, -2, -3, 2, -1, -1, -2, -1, 3, -3, -2, -2, 2, 7, -1, -3, -2, -1], [0, -3, -3, -3, -1, -2, -2, -3, -3, 3, 1, -2, 1, -1, -2, -2, 0, -3, -1, 4, -3, -2, -1],
  [-2, -1, 3, 4, -3, 0, 1, -1, 0, -3, -4, 0, -3, -3, -2, 0, -1, -4, -3, -3, 4, 1, -1], [-1, 0, 0, 1, -3, 3, 4, -2, 0, -3, -3, 1, -1, -3, -1, 0, -1, -3, -2, -2, 1, 4, -1],
  [0, -1, -1, -1, -2, -1, -1, -1, -1, -1, -1, -1, -1, -1, -2, 0, 0, -2, -1, -1, -1, -1, -1],
];
const B62_IDX = (() => { const m = new Int8Array(128).fill(22); for (let i = 0; i < B62_ORDER.length; i++) m[B62_ORDER.charCodeAt(i)] = i; return m; })();
// Semi-global alignment (end gaps free) with affine gaps (Gotoh), BLOSUM62; open 11, extend 1
function alignSequences(a, b) {
  const n = a.length, m = b.length, GO = 11, GE = 1, NEG = -1e9;
  const ai = Uint8Array.from(a, (c) => B62_IDX[c.charCodeAt(0) & 127]), bi = Uint8Array.from(b, (c) => B62_IDX[c.charCodeAt(0) & 127]);
  const W = m + 1;
  const H = new Float32Array((n + 1) * W), E = new Float32Array((n + 1) * W), F = new Float32Array((n + 1) * W);
  const TB = new Uint8Array((n + 1) * W); // 0 diag, 1 up (gap in b), 2 left (gap in a); bits 2,3: E/F continue flags
  for (let j = 0; j <= m; j++) { H[j] = 0; E[j] = NEG; F[j] = NEG; TB[j] = 2; }
  for (let i = 1; i <= n; i++) {
    H[i * W] = 0; E[i * W] = NEG; F[i * W] = NEG; TB[i * W] = 1;
    for (let j = 1; j <= m; j++) {
      const k = i * W + j;
      const eOpen = H[k - W] - GO, eExt = E[k - W] - GE; E[k] = Math.max(eOpen, eExt);
      const fOpen = H[k - 1] - GO, fExt = F[k - 1] - GE; F[k] = Math.max(fOpen, fExt);
      const d = H[k - W - 1] + B62[ai[i - 1]][bi[j - 1]];
      let best = d, t = 0;
      if (E[k] > best) { best = E[k]; t = 1; }
      if (F[k] > best) { best = F[k]; t = 2; }
      H[k] = best; TB[k] = t | (eExt >= eOpen ? 4 : 0) | (fExt >= fOpen ? 8 : 0);
    }
  }
  // free end gaps: best cell on the last row or column
  let bi_ = n, bj = m, bs = H[n * W + m];
  for (let j = 0; j <= m; j++) if (H[n * W + j] > bs) { bs = H[n * W + j]; bi_ = n; bj = j; }
  for (let i = 0; i <= n; i++) if (H[i * W + m] > bs) { bs = H[i * W + m]; bi_ = i; bj = m; }
  let i = bi_, j = bj, state = 0, ident = 0, aligned = 0, alnA = '', alnB = '';
  for (let x = n; x > i; x--) { alnA = a[x - 1] + alnA; alnB = '-' + alnB; }
  for (let y = m; y > j; y--) { alnA = '-' + alnA; alnB = b[y - 1] + alnB; }
  while (i > 0 && j > 0) {
    const k = i * W + j;
    if (state === 0) state = TB[k] & 3;
    if (state === 0) { aligned++; if (a[i - 1] === b[j - 1]) ident++; alnA = a[i - 1] + alnA; alnB = b[j - 1] + alnB; i--; j--; }
    else if (state === 1) { const cont = TB[k] & 4; alnA = a[i - 1] + alnA; alnB = '-' + alnB; i--; state = cont ? 1 : 0; }
    else { const cont = TB[k] & 8; alnA = '-' + alnA; alnB = b[j - 1] + alnB; j--; state = cont ? 2 : 0; }
  }
  while (i > 0) { alnA = a[i - 1] + alnA; alnB = '-' + alnB; i--; }
  while (j > 0) { alnA = '-' + alnA; alnB = b[j - 1] + alnB; j--; }
  return { score: bs, identical: ident, aligned, identity: aligned ? ident / aligned : 0, coverageA: n ? aligned / n : 0, coverageB: m ? aligned / m : 0, alnA, alnB };
}
// identity of a (multi-chain) search model to the target sequence(s): each model chain against its best target record
function modelTargetIdentity(atoms, chains, records) {
  const modelSeqs = modelChainSequences(atoms, chains);
  const per = modelSeqs.map((ms) => {
    let best = null;
    records.forEach((r, ri) => { const al = alignSequences(ms.seq, r.seq); if (!best || al.score > best.al.score) best = { al, record: ri }; });
    return { chain: ms.chain, length: ms.seq.length, record: best ? best.record : -1, recordName: best ? records[best.record].name : '', ...(best ? best.al : {}) };
  });
  const ident = per.reduce((s, p) => s + (p.identical || 0), 0), aligned = per.reduce((s, p) => s + (p.aligned || 0), 0);
  const modelLen = per.reduce((s, p) => s + p.length, 0);
  const usedRecords = [...new Set(per.map((p) => p.record).filter((r) => r >= 0))];
  const targetLen = usedRecords.reduce((s, r) => s + records[r].seq.length, 0);
  return { perChain: per, identity: aligned ? ident / aligned : 0, identical: ident, aligned, modelLen, targetLen, coverageModel: modelLen ? aligned / modelLen : 0, coverageTarget: targetLen ? aligned / targetLen : 0, usedRecords };
}

// ------------------------------------------------------------------ MTZ faseado (para refinamento)
// Fatores de espalhamento de Cromer-Mann (International Tables Vol. C): a1..a4, b1..b4, c
const CROMER_MANN = {
  C: [2.31, 1.02, 1.5886, 0.865, 20.8439, 10.2075, 0.5687, 51.6512, 0.2156],
  N: [12.2126, 3.1322, 2.0125, 1.1663, 0.0057, 9.8933, 28.9975, 0.5826, -11.529],
  O: [3.0485, 2.2868, 1.5463, 0.867, 13.2771, 5.7011, 0.3239, 32.9089, 0.2508],
  S: [6.9053, 5.2034, 1.4379, 1.5863, 1.4679, 22.2151, 0.2536, 56.172, 0.8669],
  P: [6.4345, 4.1791, 1.78, 1.4908, 1.9067, 27.157, 0.526, 68.1645, 1.1149],
  SE: [17.0006, 5.8196, 3.9731, 4.3543, 2.4098, 0.2726, 15.2372, 43.8163, 2.8409],
};
function formFactor(el, s2) { // s2 = 1/d²
  const c = CROMER_MANN[el] || CROMER_MANN.C;
  const x = s2 / 4;
  let f = c[8];
  for (let i = 0; i < 4; i++) f += c[i] * Math.exp(-c[i + 4] * x);
  if (!CROMER_MANN[el]) f *= (ELEMENT_Z[el] || 6) / 6;
  return f;
}
function besselRatio(x) { // I1(x)/I0(x)
  if (x < 1e-6) return x / 2;
  if (x < 3.75) {
    const t = (x / 3.75) ** 2;
    const i0 = 1 + t * (3.5156229 + t * (3.0899424 + t * (1.2067492 + t * (0.2659732 + t * (0.0360768 + t * 0.0045813)))));
    const i1 = x * (0.5 + t * (0.87890594 + t * (0.51498869 + t * (0.15084934 + t * (0.02658733 + t * (0.00301532 + t * 0.00032411))))));
    return i1 / i0;
  }
  const u = 3.75 / x;
  const i0 = 0.39894228 + u * (0.01328592 + u * (0.00225319 + u * (-0.00157565 + u * (0.00916281 + u * (-0.02057706 + u * (0.02635537 + u * (-0.01647633 + u * 0.00392377)))))));
  const i1 = 0.39894228 + u * (-0.03988024 + u * (-0.00362018 + u * (0.00163801 + u * (-0.01031555 + u * (0.02282967 + u * (-0.02895312 + u * (0.01787654 - u * 0.00420059)))))));
  return i1 / i0;
}
function hashFlag(h, k, l, n) { // conjunto livre determinístico
  let x = (h * 73856093) ^ (k * 19349663) ^ (l * 83492791);
  x = Math.imul(x ^ (x >>> 16), 0x45d9f3b); x = Math.imul(x ^ (x >>> 16), 0x45d9f3b); x ^= x >>> 16;
  return (x >>> 0) % n;
}

function wrap360(x) { let v = x % 360; if (v < 0) v += 360; v = Math.fround(v); return v >= 360 ? 0 : v; }
async function phasedMTZ(mtz, choice, model, poses, backend, progress = async () => {}) {
  const cell = makeCell(mtz.cell);
  const ops = mtz.symops;
  const nc = mtz.ncol, n = mtz.nref, D = mtz.data;
  const ih = mtz.columns.findIndex((c) => c.type === 'H');
  const MT = M3.T(cell.M);
  // reflexões: h, k, l, s²; ε, cêntricas e ausências sistemáticas
  const hs = new Float32Array(n * 4), eps = new Float32Array(n), centric = new Uint8Array(n), absent = new Uint8Array(n);
  for (let r = 0; r < n; r++) {
    const h = [Math.round(D[r * nc + ih]), Math.round(D[r * nc + ih + 1]), Math.round(D[r * nc + ih + 2])];
    const q = M3.vec(MT, h);
    hs.set([h[0], h[1], h[2], q[0] * q[0] + q[1] * q[1] + q[2] * q[2]], r * 4);
    let e = 0;
    for (const op of ops) {
      const S = op.R;
      const sh = [S[0] * h[0] + S[3] * h[1] + S[6] * h[2], S[1] * h[0] + S[4] * h[1] + S[7] * h[2], S[2] * h[0] + S[5] * h[1] + S[8] * h[2]];
      if (sh[0] === h[0] && sh[1] === h[1] && sh[2] === h[2]) {
        e++;
        const b = h[0] * op.t[0] + h[1] * op.t[1] + h[2] * op.t[2];
        if (Math.abs(b - Math.round(b)) > 1e-3) absent[r] = 1;
      }
      if (sh[0] === -h[0] && sh[1] === -h[1] && sh[2] === -h[2]) centric[r] = 1;
    }
    eps[r] = e || 1;
  }
  // átomos do modelo posicionado, expandidos para P1 (coordenadas fracionárias, B)
  const elements = [], elIndex = new Map();
  const atomEl = model.atoms.map((a) => { const e = a.element in CROMER_MANN || ELEMENT_Z[a.element] ? a.element : 'C'; if (!elIndex.has(e)) { elIndex.set(e, elements.length); elements.push(e); } return elIndex.get(e); });
  const na = model.natoms * poses.length * ops.length;
  const atoms = new Float32Array(na * 4), el = new Uint32Array(na);
  let ai = 0;
  for (const pose of poses) {
    const f = poseCartesian(model, pose, cell);
    for (let i = 0; i < model.natoms; i++) {
      const c = f(model.xyzw[i * 4], model.xyzw[i * 4 + 1], model.xyzw[i * 4 + 2]);
      const x = M3.vec(cell.M, c);
      const B = Math.min(150, Math.max(5, model.atoms[i].b || 30));
      for (const op of ops) {
        const S = op.R;
        const y = [S[0] * x[0] + S[1] * x[1] + S[2] * x[2] + op.t[0], S[3] * x[0] + S[4] * x[1] + S[5] * x[2] + op.t[1], S[6] * x[0] + S[7] * x[1] + S[8] * x[2] + op.t[2]];
        atoms.set([y[0] - Math.floor(y[0]), y[1] - Math.floor(y[1]), y[2] - Math.floor(y[2]), B], ai * 4);
        el[ai] = atomEl[i]; ai++;
      }
    }
  }
  const nel = elements.length;
  const fe = new Float32Array(n * nel);
  for (let r = 0; r < n; r++) for (let e = 0; e < nel; e++) fe[r * nel + e] = formFactor(elements[e], hs[r * 4 + 3]);
  const Fc = await backend.fcalc(hs, atoms, el, fe, nel, (f) => progress(0.9 * f));

  // observações
  const Fo = new Float32Array(n).fill(NaN), sigFo = new Float32Array(n).fill(NaN);
  for (let r = 0; r < n; r++) {
    const v = D[r * nc + choice.index];
    if (!isFinite(v) || absent[r] || hs[r * 4 + 3] === 0) continue;
    const sg = choice.sigIndex >= 0 ? D[r * nc + choice.sigIndex] : NaN;
    if (choice.intensity) { const F = Math.sqrt(Math.max(v, 0)); Fo[r] = F; sigFo[r] = isFinite(sg) ? (F > 1e-3 ? sg / (2 * F) : Math.sqrt(Math.abs(sg))) : NaN; }
    else { Fo[r] = v; sigFo[r] = sg; }
  }
  // conjunto R-free: usa o da entrada se houver
  let freeCol = mtz.columns.findIndex((c) => c.type === 'I' && /free/i.test(c.label));
  let freeFlag = new Float32Array(n), freeVal;
  if (freeCol >= 0) {
    let mx = 0; for (let r = 0; r < n; r++) { const v = D[r * nc + freeCol]; freeFlag[r] = v; if (isFinite(v)) mx = Math.max(mx, v); }
    freeVal = mx <= 1 ? 1 : 0;
  } else {
    for (let r = 0; r < n; r++) freeFlag[r] = hashFlag(hs[r * 4], hs[r * 4 + 1], hs[r * 4 + 2], 20);
    freeVal = 0;
  }
  const isFree = (r) => freeFlag[r] === freeVal;

  // escala global k·exp(-B s²/4) por regressão em bins
  const obs = [];
  for (let r = 0; r < n; r++) if (isFinite(Fo[r]) && !isFree(r)) obs.push(r);
  if (obs.length < 50) throw new Error('Too few observed reflections to scale the model.');
  obs.sort((a, b) => hs[a * 4 + 3] - hs[b * 4 + 3]);
  const nb = Math.max(6, Math.min(30, Math.floor(obs.length / 250)));
  const edges = []; for (let b = 1; b < nb; b++) edges.push(hs[obs[Math.floor(b * obs.length / nb)] * 4 + 3]);
  const binOf = (s2) => { let lo = 0, hi = edges.length; while (lo < hi) { const m = (lo + hi) >> 1; if (s2 < edges[m]) hi = m; else lo = m + 1; } return lo; };
  const Fc2 = (r) => Fc[2 * r] * Fc[2 * r] + Fc[2 * r + 1] * Fc[2 * r + 1];
  const bs = Array.from({ length: nb }, () => ({ so: 0, sc: 0, ss: 0, n: 0 }));
  for (const r of obs) { const b = bs[binOf(hs[r * 4 + 3])]; b.so += Fo[r] * Fo[r] / eps[r]; b.sc += Fc2(r) / eps[r]; b.ss += hs[r * 4 + 3]; b.n++; }
  let sx = 0, sy = 0, sxx = 0, sxy = 0, m = 0;
  for (const b of bs) if (b.n && b.sc > 0 && b.so > 0) { const x = b.ss / b.n, y = Math.log(b.so / b.sc); sx += x; sy += y; sxx += x * x; sxy += x * y; m++; }
  const slope = (m * sxy - sx * sy) / Math.max(1e-12, m * sxx - sx * sx), icpt = (sy - slope * sx) / m;
  const kScale = Math.exp(icpt / 2), Bscale = -2 * slope; // Fo ≈ k·exp(-B s²/4)·|Fc|
  const scale = (r) => kScale * Math.exp(-0.25 * Bscale * hs[r * 4 + 3]);
  // σA por bin (a partir de E normalizados), suavizado
  const st = Array.from({ length: nb }, () => ({ so: 0, sc: 0, n: 0, e22: 0, na: 0 }));
  for (const r of obs) { const b = st[binOf(hs[r * 4 + 3])]; const fc2 = Fc2(r) * scale(r) ** 2; b.so += Fo[r] * Fo[r] / eps[r]; b.sc += fc2 / eps[r]; b.n++; }
  for (const r of obs) {
    if (centric[r]) continue;
    const b = st[binOf(hs[r * 4 + 3])]; const fc2 = Fc2(r) * scale(r) ** 2;
    b.e22 += (Fo[r] * Fo[r] / eps[r] / (b.so / b.n)) * (fc2 / eps[r] / (b.sc / b.n)); b.na++;
  }
  const sa = st.map((b) => (b.na > 10 ? Math.sqrt(Math.min(0.95 ** 2, Math.max(0.05 ** 2, b.e22 / b.na - 1))) : NaN));
  for (let i = 0; i < nb; i++) if (!isFinite(sa[i])) sa[i] = 0.3;
  const saS = sa.map((v, i) => (sa[Math.max(0, i - 1)] + v + sa[Math.min(nb - 1, i + 1)]) / 3);

  // coeficientes de mapa
  const out = { FC: new Float32Array(n), PHIC: new Float32Array(n), FWT: new Float32Array(n), PHWT: new Float32Array(n), DELFWT: new Float32Array(n), PHDELWT: new Float32Array(n), FOM: new Float32Array(n).fill(NaN) };
  let rw = [0, 0], rf = [0, 0], fomSum = 0, fomN = 0, nWork = 0, nFree = 0, s2lo = Infinity, s2hi = 0;
  for (let r = 0; r < n; r++) {
    const k = scale(r), fr = Fc[2 * r] * k, fi = Fc[2 * r + 1] * k;
    const fcA = absent[r] ? 0 : Math.hypot(fr, fi);
    const phi = Math.atan2(fi, fr) / D2R;
    out.FC[r] = fcA; out.PHIC[r] = wrap360(phi);
    const b = st[binOf(hs[r * 4 + 3])], bi = binOf(hs[r * 4 + 3]);
    const sA = saS[bi], Dw = b.n ? sA * Math.sqrt(b.so / b.sc) : 0;
    let fwt, dfwt;
    if (!isFinite(Fo[r])) { fwt = Dw * fcA; dfwt = 0; }
    else {
      const eo = Fo[r] / Math.sqrt(eps[r] * b.so / b.n), ec = fcA / Math.sqrt(eps[r] * b.sc / b.n);
      const X = 2 * sA * eo * ec / (1 - sA * sA);
      const mfom = centric[r] ? Math.tanh(X / 2) : besselRatio(X);
      out.FOM[r] = mfom; fomSum += mfom; fomN++;
      fwt = centric[r] ? mfom * Fo[r] : 2 * mfom * Fo[r] - Dw * fcA;
      dfwt = mfom * Fo[r] - Dw * fcA;
      const acc = isFree(r) ? rf : rw; acc[0] += Math.abs(Fo[r] - fcA); acc[1] += Fo[r];
      if (isFree(r)) nFree++; else nWork++;
      const s2 = hs[r * 4 + 3]; if (s2 < s2lo) s2lo = s2; if (s2 > s2hi) s2hi = s2;
    }
    const sign = (v, ph) => (v < 0 ? [-v, wrap360(ph + 180)] : [v, ph]);
    [out.FWT[r], out.PHWT[r]] = sign(fwt, out.PHIC[r]);
    [out.DELFWT[r], out.PHDELWT[r]] = sign(dfwt, out.PHIC[r]);
  }
  await progress(0.95);

  // colunas: originais (H K L primeiro), F/SIGF se a entrada só tiver intensidades, R-free e as novas
  const cols = [];
  const used = new Set();
  const col = (j) => { const a = new Float32Array(n); for (let r = 0; r < n; r++) a[r] = D[r * nc + j]; return a; };
  // Map coefficients and phases left over from earlier programs (2FOFCWT/PH2FOFCWT, FWT/PHWT, FC/PHIC, HL, FOM...)
  // come from a different model: drop them so only this solution's maps are in the file. Observations,
  // sigmas, R-free flags and anomalous data are kept.
  const keepAlways = new Set([choice.index, choice.sigIndex, freeCol]);
  const drop = new Set();
  mtz.columns.forEach((c, j) => {
    if (keepAlways.has(j)) return;
    if (c.type === 'P' || c.type === 'A' || c.type === 'W') {
      drop.add(j);
      if (c.type === 'P' && j > 0 && mtz.columns[j - 1].type === 'F' && !keepAlways.has(j - 1)) drop.add(j - 1);
    }
  });
  const dropped = Array.from(drop).sort((x, y) => x - y).map((j) => mtz.columns[j].label);
  const order = [ih, ih + 1, ih + 2].concat(mtz.columns.map((_, j) => j).filter((j) => (j < ih || j > ih + 2) && !drop.has(j)));
  for (const j of order) { const c = mtz.columns[j]; cols.push({ label: c.label, type: c.type, data: col(j) }); used.add(c.label.toUpperCase()); }
  const uniq = (lab) => { let l = lab; for (let i = 2; used.has(l.toUpperCase()); i++) l = lab + '_' + i; used.add(l.toUpperCase()); return l; };
  const added = [];
  const add = (label, type, data) => { const l = uniq(label); cols.push({ label: l, type, data }); added.push(l); return l; };
  let fLabels = null;
  if (choice.intensity && !mtz.columns.some((c) => c.type === 'F')) fLabels = [add('FP', 'F', Fo), add('SIGFP', 'Q', sigFo)];
  let freeLabel = freeCol >= 0 ? mtz.columns[freeCol].label : add('FreeR_flag', 'I', freeFlag);
  add('FC', 'F', out.FC); add('PHIC', 'P', out.PHIC);
  add('FWT', 'F', out.FWT); add('PHWT', 'P', out.PHWT);
  add('DELFWT', 'F', out.DELFWT); add('PHDELWT', 'P', out.PHDELWT);
  add('FOM', 'W', out.FOM);
  const buffer = writeMTZ({ cell: mtz.cell, symops: ops, spgName: mtz.spgName || 'P 1', spgNumber: mtz.spgNumber, syminf: mtz.syminf, columns: cols, wavelength: mtz.wavelength, title: 'Sextant MR beta ' + MR_VERSION + ' phased data' });
  await progress(1);
  return {
    buffer,
    stats: {
      rwork: rw[1] ? rw[0] / rw[1] : NaN, rfree: rf[1] ? rf[0] / rf[1] : NaN, fom: fomN ? fomSum / fomN : NaN,
      k: kScale, B: Bscale, sigmaA: saS, nref: n, nobs: fomN, added, freeLabel, freeGenerated: freeCol < 0, freeVal, fLabels,
      natomsP1: na, dropped, nWork, nFree, binRanges: Array.from({ length: nb }, (_, i) => [i === 0 ? 1 / Math.sqrt(hs[obs[0] * 4 + 3]) : 1 / Math.sqrt(edges[i - 1]), i === nb - 1 ? 1 / Math.sqrt(hs[obs[obs.length - 1] * 4 + 3]) : 1 / Math.sqrt(edges[i])]), binCounts: st.map((b) => b.n), dmax: 1 / Math.sqrt(s2lo), dmin: 1 / Math.sqrt(s2hi),
    },
  };
}

const MR = {
  version: MR_VERSION, M3, quatToMat, matToQuat, rotAngle, axisRot, matToEulerZYZ, randomQuat, mulberry32, gauss,
  makeCell, parseSymop, symmetryInfo, parseMTZ, mtzColumnChoices, mtzToData, writeMTZ,
  parsePDB, parseCIF, parseCoordinates, prepareModel, writePDB, chothiaLeskRms, prepareReflections,
  ccOfF, superFibonacciRotations, rotationsForStep, packQuats, gridSpec, CPUBackend, createGPUBackend,
  stats, poseF, fixedF, searchBox, pickRotationPeaks, pickTranslationPeaks, packingClash, refinePose, nearestEquivalent,
  matthews, runMR, syntheticProtein, demoLigand, perturbModel, transformAtoms, enumerateAsu, simulateData, SPACEGROUPS, makeDemo, pdbText,
  phasedMTZ, pdbToMmcif, spaceGroupAlternatives, mtzWithSpaceGroup, mtzBufferWithSpaceGroup, SG_TABLE, formFactor, besselRatio, parseSequences, looksLikeNucleotide, proteinMass, modelChainSequences, alignSequences, modelTargetIdentity, chainSummary, chainMapping, modelChains,
  WGSL: { WGSL_GRID, WGSL_ROT, WGSL_SF, WGSL_TF, WGSL_POSE, WGSL_FC },
};
if (typeof module !== 'undefined' && module.exports) module.exports = MR;
root.MR = MR;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

;
/* FFT (mixed radix) shared with the Echo Density Viewer / Sextant MR. */
(function (root) {
  'use strict';
  function factorize(n) {
    var f = [], m = n;
    while (m % 4 === 0) { f.push(4); m /= 4; }
    while (m % 2 === 0) { f.push(2); m /= 2; }
    for (var p = 3; p * p <= m; p += 2) while (m % p === 0) { f.push(p); m /= p; }
    if (m > 1) f.push(m);
    return f;
  }
  function FFT(n) {
    this.n = n; this.f = factorize(n);
    this.c = new Float64Array(n); this.s = new Float64Array(n);
    for (var k = 0; k < n; k++) { var a = -2 * Math.PI * k / n; this.c[k] = Math.cos(a); this.s[k] = Math.sin(a); }
    this.iR = new Float64Array(n); this.iI = new Float64Array(n);
    var pmax = Math.max.apply(null, this.f.concat([1]));
    this.tr = new Float64Array(pmax); this.ti = new Float64Array(pmax);
  }
  // in-place forward transform (exp(-2 pi i jk/n)) of Float64Array re, im
  FFT.prototype.run = function (re, im) {
    var n = this.n;
    if (n === 1) return;
    this.iR.set(re); this.iI.set(im);
    this.oR = re; this.oI = im;
    this.rec(0, 1, 0, n, 0);
  };
  FFT.prototype.rec = function (inOff, stride, outOff, len, fi) {
    var oR = this.oR, oI = this.oI;
    if (len === 1) { oR[outOff] = this.iR[inOff]; oI[outOff] = this.iI[inOff]; return; }
    var p = this.f[fi], m = len / p, q, r, k;
    for (q = 0; q < p; q++) this.rec(inOff + q * stride, stride * p, outOff + q * m, m, fi + 1);
    var n = this.n, C = this.c, S = this.s, tr = this.tr, ti = this.ti, tw = n / len, np = n / p;
    if (p === 2) {
      for (k = 0; k < m; k++) {
        var a = outOff + k, b = a + m, w = k * tw;
        var br = oR[b] * C[w] - oI[b] * S[w], bi = oR[b] * S[w] + oI[b] * C[w];
        var ar = oR[a], ai = oI[a];
        oR[a] = ar + br; oI[a] = ai + bi; oR[b] = ar - br; oI[b] = ai - bi;
      }
      return;
    }
    if (p === 4) {
      for (k = 0; k < m; k++) {
        var i0 = outOff + k, i1 = i0 + m, i2 = i1 + m, i3 = i2 + m;
        var w1 = k * tw, w2 = 2 * k * tw, w3 = 3 * k * tw;
        var x0r = oR[i0], x0i = oI[i0];
        var x1r = oR[i1] * C[w1] - oI[i1] * S[w1], x1i = oR[i1] * S[w1] + oI[i1] * C[w1];
        var x2r = oR[i2] * C[w2] - oI[i2] * S[w2], x2i = oR[i2] * S[w2] + oI[i2] * C[w2];
        var x3r = oR[i3] * C[w3] - oI[i3] * S[w3], x3i = oR[i3] * S[w3] + oI[i3] * C[w3];
        var t0r = x0r + x2r, t0i = x0i + x2i, t1r = x0r - x2r, t1i = x0i - x2i;
        var t2r = x1r + x3r, t2i = x1i + x3i, t3r = x1r - x3r, t3i = x1i - x3i;
        // forward: multiply t3 by -i
        oR[i0] = t0r + t2r; oI[i0] = t0i + t2i;
        oR[i2] = t0r - t2r; oI[i2] = t0i - t2i;
        oR[i1] = t1r + t3i; oI[i1] = t1i - t3r;
        oR[i3] = t1r - t3i; oI[i3] = t1i + t3r;
      }
      return;
    }
    for (k = 0; k < m; k++) {
      for (q = 0; q < p; q++) {
        var idx = outOff + q * m + k, ww = (q * k * tw) % n;
        tr[q] = oR[idx] * C[ww] - oI[idx] * S[ww]; ti[q] = oR[idx] * S[ww] + oI[idx] * C[ww];
      }
      for (r = 0; r < p; r++) {
        var sr = 0, si = 0;
        for (q = 0; q < p; q++) { var w3b = (q * r * np) % n; sr += tr[q] * C[w3b] - ti[q] * S[w3b]; si += tr[q] * S[w3b] + ti[q] * C[w3b]; }
        oR[outOff + k + r * m] = sr; oI[outOff + k + r * m] = si;
      }
    }
  };

  function niceSize(n) {
    n = Math.max(2, Math.ceil(n));
    for (;;) {
      if (n % 2 === 0) {
        var m = n;
        while (m % 2 === 0) m /= 2; while (m % 3 === 0) m /= 3; while (m % 5 === 0) m /= 5;
        if (m === 1) return n;
      }
      n++;
    }
  }

  function fft3d(re, im, N, progress) {
    var nx = N[0], ny = N[1], nz = N[2], axes = [nx, ny, nz];
    for (var ax = 0; ax < 3; ax++) {
      var len = axes[ax], fft = new FFT(len), lr = new Float64Array(len), li = new Float64Array(len);
      var stride = ax === 0 ? 1 : ax === 1 ? nx : nx * ny;
      var o1 = ax === 0 ? ny : nx, o2 = ax === 2 ? ny : nz; // the two other axes
      for (var b = 0; b < o2; b++) {
        for (var a = 0; a < o1; a++) {
          var base;
          if (ax === 0) base = nx * (a + ny * b);
          else if (ax === 1) base = a + nx * ny * b;
          else base = a + nx * b;
          for (var t = 0, p = base; t < len; t++, p += stride) { lr[t] = re[p]; li[t] = im[p]; }
          fft.run(lr, li);
          for (t = 0, p = base; t < len; t++, p += stride) { re[p] = lr[t]; im[p] = li[t]; }
        }
        if (progress && (b & 7) === 0) progress((ax + b / o2) / 3);
      }
    }
  }

  /* Map synthesis. opts: {h,k,l: Int32Array, F, phi(deg): Float32Array, cell:[6], symops:[{R,t}], rate, maxPoints}
     returns {data: Float32Array (x fastest), N:[3]} with rho(x) = sum_h F(h) exp(i phi) exp(-2 pi i h.x) */
  function synthesize(opts, progress) {
    var H = opts.h, K = opts.k, L = opts.l, F = opts.F, P = opts.phi, nref = H.length, ops = opts.symops;
    var hmax = [0, 0, 0];
    var i, j;
    for (i = 0; i < nref; i++) {
      if (!(F[i] === F[i]) || !(P[i] === P[i])) continue;
      // expanded indices bounded by max |h|,|k|,|l| over symmetry mates
      for (j = 0; j < ops.length; j++) {
        var R = ops[j].R;
        var h2 = H[i] * R[0] + K[i] * R[3] + L[i] * R[6], k2 = H[i] * R[1] + K[i] * R[4] + L[i] * R[7], l2 = H[i] * R[2] + K[i] * R[5] + L[i] * R[8];
        if (Math.abs(h2) > hmax[0]) hmax[0] = Math.abs(h2);
        if (Math.abs(k2) > hmax[1]) hmax[1] = Math.abs(k2);
        if (Math.abs(l2) > hmax[2]) hmax[2] = Math.abs(l2);
      }
    }
    var dmin = opts.dmin || 2.0, rate = opts.rate || 3, maxPts = opts.maxPoints || 36e6, N;
    for (;;) {
      N = [0, 1, 2].map(function (d) { return niceSize(Math.max(2 * hmax[d] + 1, opts.cell[d] / (dmin / rate))); });
      if (N[0] * N[1] * N[2] <= maxPts || rate <= 2.0) break;
      rate -= 0.25;
    }
    var total = N[0] * N[1] * N[2];
    var re = new Float32Array(total), im = new Float32Array(total);
    var twoPi = 2 * Math.PI, d2r = Math.PI / 180;
    function put(h, k, l, amp, ph) {
      var a = ((h % N[0]) + N[0]) % N[0], b = ((k % N[1]) + N[1]) % N[1], c = ((l % N[2]) + N[2]) % N[2];
      var idx = a + N[0] * (b + N[1] * c);
      re[idx] = amp * Math.cos(ph); im[idx] = amp * Math.sin(ph);
    }
    for (i = 0; i < nref; i++) {
      var f = F[i], ph = P[i];
      if (!(f === f) || !(ph === ph) || f === 0) continue;
      if (H[i] === 0 && K[i] === 0 && L[i] === 0) continue;
      ph *= d2r;
      for (j = 0; j < ops.length; j++) {
        var Rm = ops[j].R, T = ops[j].t;
        var hh = Math.round(H[i] * Rm[0] + K[i] * Rm[3] + L[i] * Rm[6]);
        var kk = Math.round(H[i] * Rm[1] + K[i] * Rm[4] + L[i] * Rm[7]);
        var ll = Math.round(H[i] * Rm[2] + K[i] * Rm[5] + L[i] * Rm[8]);
        var shift = twoPi * (H[i] * T[0] + K[i] * T[1] + L[i] * T[2]);
        var p2 = ph - shift;
        put(hh, kk, ll, f, p2);
        put(-hh, -kk, -ll, f, -p2);
      }
    }
    fft3dF32(re, im, N, progress);
    return { data: re, N: N, rate: rate };
  }
  // Float32 storage wrapper for fft3d (uses Float64 line buffers internally)
  function fft3dF32(re, im, N, progress) { fft3d(re, im, N, progress); }

  root.DVFFT = { FFT: FFT, fft3d: fft3d, synthesize: synthesize, niceSize: niceSize, factorize: factorize };
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));
if (typeof module !== 'undefined' && module.exports) module.exports = globalThis.DVFFT;

;
/* Sextant Events — pan-dataset density analysis (PanDDA-style) for weak binders. Echo Life Sciences.
 * Runs in Web Workers and on the page; the per-point statistics run on the GPU (WebGPU) with a CPU fallback.
 *
 * Method (after Pearce et al. 2017, PanDDA; and PanDDA 2, Pearce/Skyner/Krojer 2022–24):
 *  1  every data set's 2mFo−DFc map (FWT/PHWT of its own refined apo model) is truncated to the resolution of its shell,
 *     put on the reference's Wilson scale (isotropic B), normalised, and sampled on one Cartesian grid around the
 *     reference protein, after a LOCAL superposition (one transform per reference Cα, from the Cα within 8 Å);
 *  2  for each test data set, the ground state is its K nearest data sets in map-correlation space (PanDDA 2), taken from
 *     the pool of data sets at the same or better resolution (optionally only those named as apo);
 *  3  at every grid point, mean μ and an uncertainty-adjusted spread σ_adj are fitted by maximum likelihood with each
 *     comparator's own map uncertainty σ_i (Q–Q estimate), and the Z-map is z = (ρ − μ) / √(σ_adj² + σ_t²)  [GPU];
 *  4  events: connected clusters of Z above a cut-off with a minimum peak and volume;
 *  5  the background density correction (BDC) is the fraction of the mean map to subtract so that the local
 *     correlation of the event map with the mean map drops furthest below its global value;
 *     event map = (ρ − BDC·μ) / (1 − BDC).  Weak binders show up at high BDC (low 1 − BDC).
 */
(function (root) {
'use strict';
const EV = root.EV || (root.EV = {});
EV.VERSION = '0.4.4.0'; // bump on every change

const WATERS = new Set(['HOH', 'WAT', 'H2O', 'DOD']);

// ------------------------------------------------------------------ models
function parseAtoms(text) {
  const atoms = [];
  for (const l of text.split('\n')) {
    if (!(l.startsWith('ATOM  ') || l.startsWith('HETATM'))) continue;
    const alt = l[16]; if (alt !== ' ' && alt !== 'A') continue;
    const resName = l.slice(17, 20).trim();
    const el = (l.slice(76, 78).trim() || l.slice(12, 14).trim().replace(/[0-9]/g, '')).toUpperCase();
    if (el === 'H' || el === 'D') continue;
    atoms.push({ het: l.startsWith('HETATM'), name: l.slice(12, 16).trim(), resName, chain: l[21], resSeq: parseInt(l.slice(22, 26), 10), p: [+l.slice(30, 38), +l.slice(38, 46), +l.slice(46, 54)], b: +l.slice(60, 66) || 30, el, line: l });
  }
  return atoms;
}
function caList(atoms) { return atoms.filter((a) => !a.het && a.name === 'CA'); }
function pdbHeader(text) {
  const num = (re) => { const m = re.exec(text); return m ? parseFloat(m[1]) : null; };
  const cr = text.split('\n').find((s) => s.startsWith('CRYST1'));
  return {
    rwork: num(/R VALUE\s+\(WORKING SET\)\s*:\s*([0-9.]+)/), rfree: num(/FREE R VALUE\s*:\s*([0-9.]+)/), dmin: num(/RESOLUTION RANGE HIGH \(ANGSTROMS\)\s*:\s*([0-9.]+)/),
    cell: cr ? [+cr.slice(6, 15), +cr.slice(15, 24), +cr.slice(24, 33), +cr.slice(33, 40), +cr.slice(40, 47), +cr.slice(47, 54)] : null, spg: cr ? cr.slice(55, 66).trim() : null,
  };
}

// ------------------------------------------------------------------ superposition (Horn quaternion, Jacobi eigen)
function jacobi4(A) {
  const a = A.map((r) => r.slice()), v = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]];
  for (let sweep = 0; sweep < 50; sweep++) {
    let off = 0; for (let i = 0; i < 4; i++) for (let j = i + 1; j < 4; j++) off += a[i][j] * a[i][j];
    if (off < 1e-20) break;
    for (let p = 0; p < 4; p++) for (let q = p + 1; q < 4; q++) {
      if (Math.abs(a[p][q]) < 1e-30) continue;
      const th = (a[q][q] - a[p][p]) / (2 * a[p][q]), t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < 4; k++) { const akp = a[k][p], akq = a[k][q]; a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq; }
      for (let k = 0; k < 4; k++) { const apk = a[p][k], aqk = a[q][k]; a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk; }
      for (let k = 0; k < 4; k++) { const vkp = v[k][p], vkq = v[k][q]; v[k][p] = c * vkp - s * vkq; v[k][q] = s * vkp + c * vkq; }
    }
  }
  return { values: [0, 1, 2, 3].map((i) => a[i][i]), vectors: v };
}
/* R, t with R·P + t ≈ Q (least squares); weights optional */
function superpose(P, Q, W) {
  const n = P.length; let ws = 0; const cp = [0, 0, 0], cq = [0, 0, 0];
  for (let i = 0; i < n; i++) { const w = W ? W[i] : 1; ws += w; for (let k = 0; k < 3; k++) { cp[k] += w * P[i][k]; cq[k] += w * Q[i][k]; } }
  for (let k = 0; k < 3; k++) { cp[k] /= ws; cq[k] /= ws; }
  const S = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let i = 0; i < n; i++) { const w = W ? W[i] : 1; for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) S[a][b] += w * (P[i][a] - cp[a]) * (Q[i][b] - cq[b]); }
  const [[xx, xy, xz], [yx, yy, yz], [zx, zy, zz]] = S;
  const N = [[xx + yy + zz, yz - zy, zx - xz, xy - yx], [yz - zy, xx - yy - zz, xy + yx, zx + xz], [zx - xz, xy + yx, -xx + yy - zz, yz + zy], [xy - yx, zx + xz, yz + zy, -xx - yy + zz]];
  const e = jacobi4(N); let bi = 0; for (let i = 1; i < 4; i++) if (e.values[i] > e.values[bi]) bi = i;
  const [w, x, y, z] = [0, 1, 2, 3].map((k) => e.vectors[k][bi]);
  const R = [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y), 2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x), 2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)];
  const t = [cq[0] - (R[0] * cp[0] + R[1] * cp[1] + R[2] * cp[2]), cq[1] - (R[3] * cp[0] + R[4] * cp[1] + R[5] * cp[2]), cq[2] - (R[6] * cp[0] + R[7] * cp[1] + R[8] * cp[2])];
  let s2 = 0; for (let i = 0; i < n; i++) { const p = P[i], q = Q[i]; const r = [R[0] * p[0] + R[1] * p[1] + R[2] * p[2] + t[0] - q[0], R[3] * p[0] + R[4] * p[1] + R[5] * p[2] + t[1] - q[1], R[6] * p[0] + R[7] * p[1] + R[8] * p[2] + t[2] - q[2]]; s2 += r[0] * r[0] + r[1] * r[1] + r[2] * r[2]; }
  return { R, t, rmsd: Math.sqrt(s2 / Math.max(1, n)), n };
}
const apply = (T, p) => [T.R[0] * p[0] + T.R[1] * p[1] + T.R[2] * p[2] + T.t[0], T.R[3] * p[0] + T.R[4] * p[1] + T.R[5] * p[2] + T.t[1], T.R[6] * p[0] + T.R[7] * p[1] + T.R[8] * p[2] + T.t[2]];
const invert = (T) => { const R = T.R, Rt = [R[0], R[3], R[6], R[1], R[4], R[7], R[2], R[5], R[8]]; const t = [-(Rt[0] * T.t[0] + Rt[1] * T.t[1] + Rt[2] * T.t[2]), -(Rt[3] * T.t[0] + Rt[4] * T.t[1] + Rt[5] * T.t[2]), -(Rt[6] * T.t[0] + Rt[7] * T.t[1] + Rt[8] * T.t[2])]; return { R: Rt, t }; };
/* reference -> data set: one global transform and one local transform per reference Cα (Cα within 8 Å) */
function alignToReference(refCA, dsCA, radius) {
  const key = (a) => a.chain + '|' + a.resSeq;
  const dm = new Map(dsCA.map((a) => [key(a), a.p]));
  const pairs = refCA.map((a, i) => ({ i, p: a.p, q: dm.get(key(a)) })).filter((x) => x.q);
  if (pairs.length < 10) {
    // chains may be named differently: match by residue number only
    const dm2 = new Map(dsCA.map((a) => [a.resSeq + a.resName, a.p]));
    pairs.length = 0; refCA.forEach((a, i) => { const q = dm2.get(a.resSeq + a.resName); if (q) pairs.push({ i, p: a.p, q }); });
  }
  if (pairs.length < 3) throw new Error('fewer than 3 Cα atoms in common with the reference model');
  const global = superpose(pairs.map((x) => x.p), pairs.map((x) => x.q));
  const R2 = (radius || 8) ** 2, local = new Float64Array(refCA.length * 12);
  for (let i = 0; i < refCA.length; i++) {
    const c = refCA[i].p, near = pairs.filter((x) => (x.p[0] - c[0]) ** 2 + (x.p[1] - c[1]) ** 2 + (x.p[2] - c[2]) ** 2 <= R2);
    const T = near.length >= 4 ? superpose(near.map((x) => x.p), near.map((x) => x.q)) : global;
    local.set(T.R, 12 * i); local.set(T.t, 12 * i + 9);
  }
  return { global: { R: global.R, t: global.t }, rmsd: global.rmsd, nPairs: pairs.length, local };
}

// ------------------------------------------------------------------ the reference grid
/* Cartesian grid (spacing h) over the reference protein; points within maskRadius of a protein atom are analysed */
function buildGrid(refText, h, maskRadius) {
  const atoms = parseAtoms(refText).filter((a) => !a.het || !WATERS.has(a.resName)).filter((a) => !a.het);
  const ca = caList(atoms);
  const mn = [Infinity, Infinity, Infinity], mx = [-Infinity, -Infinity, -Infinity];
  for (const a of atoms) for (let k = 0; k < 3; k++) { mn[k] = Math.min(mn[k], a.p[k]); mx[k] = Math.max(mx[k], a.p[k]); }
  const pad = maskRadius + 2 * h;
  const origin = mn.map((v) => Math.floor((v - pad) / h) * h);
  const n = [0, 1, 2].map((k) => Math.ceil((mx[k] + pad - origin[k]) / h) + 1);
  const total = n[0] * n[1] * n[2];
  const mask = new Int32Array(total).fill(-1);
  const r = Math.ceil(maskRadius / h), R2 = maskRadius * maskRadius;
  for (const a of atoms) {
    const g = [0, 1, 2].map((k) => Math.round((a.p[k] - origin[k]) / h));
    for (let dz = -r; dz <= r; dz++) for (let dy = -r; dy <= r; dy++) for (let dx = -r; dx <= r; dx++) {
      const i = g[0] + dx, j = g[1] + dy, k = g[2] + dz;
      if (i < 0 || j < 0 || k < 0 || i >= n[0] || j >= n[1] || k >= n[2]) continue;
      const x = origin[0] + i * h - a.p[0], y = origin[1] + j * h - a.p[1], z = origin[2] + k * h - a.p[2];
      if (x * x + y * y + z * z <= R2) mask[i + n[0] * (j + n[1] * k)] = 0;
    }
  }
  let P = 0; for (let i = 0; i < total; i++) if (mask[i] === 0) mask[i] = P++; else mask[i] = -1;
  const pts = new Float32Array(3 * P), boxIdx = new Int32Array(P);
  for (let k = 0; k < n[2]; k++) for (let j = 0; j < n[1]; j++) for (let i = 0; i < n[0]; i++) {
    const b = i + n[0] * (j + n[1] * k), p = mask[b]; if (p < 0) continue;
    pts[3 * p] = origin[0] + i * h; pts[3 * p + 1] = origin[1] + j * h; pts[3 * p + 2] = origin[2] + k * h; boxIdx[p] = b;
  }
  // nearest reference Cα of every point (for the local transforms)
  const nearCA = new Int32Array(P);
  const G = 6, hash = new Map(), hk = (x, y, z) => x + ',' + y + ',' + z;
  ca.forEach((a, i) => { const k = hk(Math.floor(a.p[0] / G), Math.floor(a.p[1] / G), Math.floor(a.p[2] / G)); if (!hash.has(k)) hash.set(k, []); hash.get(k).push(i); });
  for (let p = 0; p < P; p++) {
    const x = pts[3 * p], y = pts[3 * p + 1], z = pts[3 * p + 2], gx = Math.floor(x / G), gy = Math.floor(y / G), gz = Math.floor(z / G);
    let best = -1, bd = Infinity;
    for (let rr = 1; rr <= 3 && best < 0; rr++) {
      for (let a = -rr; a <= rr; a++) for (let b = -rr; b <= rr; b++) for (let c = -rr; c <= rr; c++) {
        const L = hash.get(hk(gx + a, gy + b, gz + c)); if (!L) continue;
        for (const i of L) { const q = ca[i].p, d = (q[0] - x) ** 2 + (q[1] - y) ** 2 + (q[2] - z) ** 2; if (d < bd) { bd = d; best = i; } }
      }
    }
    nearCA[p] = Math.max(0, best);
  }
  return { origin, n, h, P, pts, boxIdx, mask, nearCA, refCA: ca.map((a) => ({ chain: a.chain, resSeq: a.resSeq, resName: a.resName, p: a.p })) };
}

// ------------------------------------------------------------------ maps
function mtzCol(pm, l) { const j = pm.columns.findIndex((c) => c.label === l); if (j < 0) return null; const a = new Float32Array(pm.nref); for (let r = 0; r < pm.nref; r++) a[r] = pm.data[r * pm.ncol + j]; return a; }
function mapColumns(pm) {
  const labels = pm.columns.map((c) => c.label);
  for (const [f, p] of [['FWT', 'PHWT'], ['2FOFCWT', 'PH2FOFCWT'], ['2FOFCWT_iso-fill', 'PH2FOFCWT_iso-fill']]) if (labels.includes(f) && labels.includes(p)) return [f, p];
  throw new Error('no 2mFo−DFc map coefficients (FWT/PHWT) in the MTZ');
}
function s2Of(cellM, h, k, l) { const MT = [cellM[0], cellM[3], cellM[6], cellM[1], cellM[4], cellM[7], cellM[2], cellM[5], cellM[8]]; const q = [MT[0] * h + MT[1] * k + MT[2] * l, MT[3] * h + MT[4] * k + MT[5] * l, MT[6] * h + MT[7] * k + MT[8] * l]; return q[0] * q[0] + q[1] * q[1] + q[2] * q[2]; }
/* ⟨F²⟩ in shells of s² (Wilson-type scaling between data sets) */
function shellMeans(pm, cols, s2max, nb) {
  const cell = MR.makeCell(pm.cell), H = mtzCol(pm, 'H'), K = mtzCol(pm, 'K'), L = mtzCol(pm, 'L'), F = mtzCol(pm, cols[0]);
  const sum = new Float64Array(nb), cnt = new Float64Array(nb);
  for (let r = 0; r < pm.nref; r++) { if (!isFinite(F[r])) continue; const s2 = s2Of(cell.M, H[r], K[r], L[r]); if (s2 > s2max || s2 <= 0) continue; const b = Math.min(nb - 1, Math.floor(s2 / s2max * nb)); sum[b] += F[r] * F[r]; cnt[b]++; }
  return Array.from(sum, (s, i) => (cnt[i] > 10 ? s / cnt[i] : null));
}
/* one data set: 2mFo−DFc map at resolution d, scaled to the reference, sampled on the grid points (in σ units) */
function sampleDataset(d) {
  const pm = MR.parseMTZ(d.mtzBuf), cols = mapColumns(pm);
  const cell = MR.makeCell(pm.cell);
  const H = mtzCol(pm, 'H'), K = mtzCol(pm, 'K'), L = mtzCol(pm, 'L'), F = mtzCol(pm, cols[0]), PH = mtzCol(pm, cols[1]);
  const s2cut = 1 / (d.dres * d.dres);
  // isotropic B to the reference ⟨F²⟩ curve: ln(ref/this) = c − B s²/2 fitted over the common shells
  let B = 0;
  if (d.refShells) {
    const mine = shellMeans(pm, cols, d.refS2max, d.refShells.length);
    const xs = [], ys = [];
    mine.forEach((m, i) => { const r = d.refShells[i]; const s2 = (i + 0.5) / mine.length * d.refS2max; if (m && r && s2 <= s2cut) { xs.push(s2); ys.push(Math.log(r / m)); } });
    if (xs.length >= 4) { const mx = xs.reduce((a, b) => a + b) / xs.length, my = ys.reduce((a, b) => a + b) / ys.length; let sxy = 0, sxx = 0; xs.forEach((x, i) => { sxy += (x - mx) * (ys[i] - my); sxx += (x - mx) ** 2; }); B = -2 * sxy / sxx; B = Math.max(-40, Math.min(40, B)); }
  }
  const Fs = new Float32Array(pm.nref);
  for (let r = 0; r < pm.nref; r++) {
    if (!isFinite(F[r]) || !isFinite(PH[r])) { Fs[r] = NaN; continue; }
    const s2 = s2Of(cell.M, H[r], K[r], L[r]);
    Fs[r] = s2 > s2cut ? NaN : F[r] * Math.exp(-B * s2 / 4);
  }
  const syn = DVFFT.synthesize({ h: Int32Array.from(H), k: Int32Array.from(K), l: Int32Array.from(L), F: Fs, phi: PH, cell: pm.cell, symops: pm.symops, dmin: d.dres, rate: d.rate || 2.5, maxPoints: 20e6 });
  const N = syn.N, data = syn.data;
  let s = 0, s2 = 0; for (let i = 0; i < data.length; i++) { s += data[i]; s2 += data[i] * data[i]; }
  const mean = s / data.length, rms = Math.sqrt(Math.max(1e-20, s2 / data.length - mean * mean));
  // sample: reference point -> data set (local transform of the nearest reference Cα) -> fractional -> trilinear
  const P = d.P, pts = d.pts, nearCA = d.nearCA, T = d.local, out = new Float32Array(P), M = cell.M;
  const at = (i, j, k) => data[(((i % N[0]) + N[0]) % N[0]) + N[0] * ((((j % N[1]) + N[1]) % N[1]) + N[1] * (((k % N[2]) + N[2]) % N[2]))];
  for (let p = 0; p < P; p++) {
    const o = 12 * nearCA[p], x = pts[3 * p], y = pts[3 * p + 1], z = pts[3 * p + 2];
    const cx = T[o] * x + T[o + 1] * y + T[o + 2] * z + T[o + 9], cy = T[o + 3] * x + T[o + 4] * y + T[o + 5] * z + T[o + 10], cz = T[o + 6] * x + T[o + 7] * y + T[o + 8] * z + T[o + 11];
    const fx = (M[0] * cx + M[1] * cy + M[2] * cz) * N[0], fy = (M[3] * cx + M[4] * cy + M[5] * cz) * N[1], fz = (M[6] * cx + M[7] * cy + M[8] * cz) * N[2];
    const i = Math.floor(fx), j = Math.floor(fy), k = Math.floor(fz), u = fx - i, v = fy - j, w = fz - k;
    const c00 = at(i, j, k) * (1 - u) + at(i + 1, j, k) * u, c10 = at(i, j + 1, k) * (1 - u) + at(i + 1, j + 1, k) * u;
    const c01 = at(i, j, k + 1) * (1 - u) + at(i + 1, j, k + 1) * u, c11 = at(i, j + 1, k + 1) * (1 - u) + at(i + 1, j + 1, k + 1) * u;
    out[p] = (((c00 * (1 - v) + c10 * v) * (1 - w) + (c01 * (1 - v) + c11 * v) * w) - mean) / rms;
  }
  // normalise inside the mask too (each map then has mean 0 and unit spread over the analysed volume)
  let ms = 0, ms2 = 0; for (let p = 0; p < P; p++) { ms += out[p]; ms2 += out[p] * out[p]; }
  const mm = ms / P, mr = Math.sqrt(Math.max(1e-20, ms2 / P - mm * mm));
  for (let p = 0; p < P; p++) out[p] = (out[p] - mm) / mr;
  return { map: out, B, grid: N, cols };
}

// ------------------------------------------------------------------ statistics
function correlation(a, b, step) {
  step = step || 1; let sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0, n = 0;
  for (let i = 0; i < a.length; i += step) { const x = a[i], y = b[i]; sa += x; sb += y; saa += x * x; sbb += y * y; sab += x * y; n++; }
  const va = saa - sa * sa / n, vb = sbb - sb * sb / n; return va > 0 && vb > 0 ? (sab - sa * sb / n) / Math.sqrt(va * vb) : 0;
}
/* inverse of the standard normal CDF (Acklam) */
function normInv(p) {
  const a = [-3.969683028665376e1, 2.209460984245205e2, -2.759285104469687e2, 1.38357751867269e2, -3.066479806614716e1, 2.506628277459239], b = [-5.447609879822406e1, 1.615858368580409e2, -1.556989798598866e2, 6.680131188771972e1, -1.328068155288572e1], c = [-7.784894002430293e-3, -3.223964580411365e-1, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783], dd = [7.784695709041462e-3, 3.224671290700398e-1, 2.445134137142996, 3.754408661907416];
  const pl = 0.02425; let q, r;
  if (p < pl) { q = Math.sqrt(-2 * Math.log(p)); return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((dd[0] * q + dd[1]) * q + dd[2]) * q + dd[3]) * q + 1); }
  if (p > 1 - pl) { q = Math.sqrt(-2 * Math.log(1 - p)); return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((dd[0] * q + dd[1]) * q + dd[2]) * q + dd[3]) * q + 1); }
  q = p - 0.5; r = q * q; return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
}
/* map uncertainty σ_i: slope of the central part of the Q–Q plot of (ρ_i − μ) against normal quantiles */
function qqSigma(x, mu, step) {
  step = step || 3; const d = [];
  for (let i = 0; i < x.length; i += step) d.push(x[i] - mu[i]);
  d.sort((a, b) => a - b);
  const n = d.length; let sxy = 0, sxx = 0, sx = 0, sy = 0, m = 0;
  for (let i = 0; i < n; i++) { const q = normInv((i + 0.5) / n); if (q < -1.5 || q > 1.5) continue; sx += q; sy += d[i]; sxy += q * d[i]; sxx += q * q; m++; }
  const slope = (sxy - sx * sy / m) / (sxx - sx * sx / m);
  return Math.max(0.02, slope);
}

/* --- GPU kernel: for every (test data set, grid point): μ and σ_adj over its comparators, then z and μ out. --- */
const WGSL_Z = `
struct Params { nPts: u32, nTest: u32, K: u32, nMaps: u32, trim: f32, pad0: u32, pad1: u32, pad2: u32 };
@group(0) @binding(0) var<storage, read> maps: array<f32>;      // nMaps × nPts (map-major)
@group(0) @binding(1) var<storage, read> comps: array<u32>;     // nTest × K  (indices into maps)
@group(0) @binding(2) var<storage, read> tests: array<u32>;     // nTest     (index of the test map)
@group(0) @binding(3) var<storage, read> sig: array<f32>;       // nMaps     (σ_i)
@group(0) @binding(4) var<storage, read_write> zout: array<f32>; // nTest × nPts
@group(0) @binding(5) var<storage, read_write> mout: array<f32>; // nTest × nPts
@group(0) @binding(6) var<uniform> P: Params;
// ML spread s with per-map uncertainty σ_k: solve Σ_k[(d_k²/(s²+σ_k²)²) − 1/(s²+σ_k²)] = 0 by bisection, over the kept comparators
fn spread(base: u32, p: u32, mu: f32, keep: ptr<function, array<u32, 64>>, n: u32) -> f32 {
  var v = 0.0;
  for (var k = 0u; k < P.K; k++) { if ((*keep)[k] == 1u) { let d = maps[comps[base + k] * P.nPts + p] - mu; v += d * d; } }
  var lo = 0.0; var hi = sqrt(v / f32(max(n, 2u) - 1u)) * 2.0 + 0.5;
  for (var it = 0u; it < 24u; it++) {
    let s = 0.5 * (lo + hi); var gsum = 0.0;
    for (var k = 0u; k < P.K; k++) {
      if ((*keep)[k] == 0u) { continue; }
      let ci = comps[base + k]; let d = maps[ci * P.nPts + p] - mu; let sg = sig[ci];
      let w = s * s + sg * sg; gsum += d * d / (w * w) - 1.0 / w;
    }
    if (gsum > 0.0) { lo = s; } else { hi = s; }
  }
  return 0.5 * (lo + hi);
}
@compute @workgroup_size(128)
fn main(@builtin(global_invocation_id) g: vec3<u32>) {
  let p = g.x; let t = g.y;
  if (p >= P.nPts || t >= P.nTest) { return; }
  let base = t * P.K;
  var keep: array<u32, 64>;
  for (var k = 0u; k < 64u; k++) { keep[k] = select(0u, 1u, k < P.K); }
  var mu = 0.0;
  for (var k = 0u; k < P.K; k++) { mu += maps[comps[base + k] * P.nPts + p]; }
  mu = mu / f32(P.K);
  var sadj = spread(base, p, mu, &keep, P.K);
  // robust pass: comparators far from the fit (a ligand or a changed side chain in a comparator) are left out and μ, s are refitted
  if (P.trim > 0.0) {
    var n = 0u; var msum = 0.0;
    for (var k = 0u; k < P.K; k++) {
      let ci = comps[base + k]; let d = maps[ci * P.nPts + p] - mu; let sg = sig[ci];
      if (abs(d) <= P.trim * sqrt(sadj * sadj + sg * sg)) { n += 1u; msum += maps[ci * P.nPts + p]; } else { keep[k] = 0u; }
    }
    if (n >= max(4u, P.K / 2u) && n < P.K) { mu = msum / f32(n); sadj = spread(base, p, mu, &keep, n); }
  }
  let ti = tests[t]; let st = sig[ti];
  let x = maps[ti * P.nPts + p];
  zout[t * P.nPts + p] = (x - mu) / sqrt(sadj * sadj + st * st);
  mout[t * P.nPts + p] = mu;
}`;
/* the same statistics on the CPU (one point): μ, s over the comparators cm (values) with uncertainties cg */
function pointStats(cm, cg, K, p, trim) {
  const keep = new Uint8Array(K).fill(1);
  const spread = (mu, n) => {
    let v = 0; for (let k = 0; k < K; k++) if (keep[k]) { const d = cm[k][p] - mu; v += d * d; }
    let lo = 0, hi = Math.sqrt(v / (Math.max(n, 2) - 1)) * 2 + 0.5;
    for (let it = 0; it < 24; it++) { const s = 0.5 * (lo + hi); let g = 0; for (let k = 0; k < K; k++) { if (!keep[k]) continue; const d = cm[k][p] - mu, w = s * s + cg[k] * cg[k]; g += d * d / (w * w) - 1 / w; } if (g > 0) lo = s; else hi = s; }
    return 0.5 * (lo + hi);
  };
  let mu = 0; for (let k = 0; k < K; k++) mu += cm[k][p]; mu /= K;
  let sa = spread(mu, K);
  if (trim > 0) {
    let n = 0, ms = 0;
    for (let k = 0; k < K; k++) { const d = cm[k][p] - mu; if (Math.abs(d) <= trim * Math.sqrt(sa * sa + cg[k] * cg[k])) { n++; ms += cm[k][p]; } else keep[k] = 0; }
    if (n >= Math.max(4, K >> 1) && n < K) { mu = ms / n; sa = spread(mu, n); }
  }
  return [mu, sa];
}
function zmapsCPU(maps, nPts, tests, comps, K, sig, trim) {
  const nT = tests.length, Z = [], M = [];
  for (let t = 0; t < nT; t++) {
    const z = new Float32Array(nPts), m = new Float32Array(nPts), cs = comps.slice(t * K, t * K + K), mt = maps[tests[t]], st = sig[tests[t]];
    const cm = cs.map((c) => maps[c]), cg = cs.map((c) => sig[c]);
    for (let p = 0; p < nPts; p++) {
      const [mu, sa] = pointStats(cm, cg, K, p, trim || 0);
      z[p] = (mt[p] - mu) / Math.sqrt(sa * sa + st * st); m[p] = mu;
    }
    Z.push(z); M.push(m);
  }
  return { Z, M };
}
let gpuDev = null;
async function gpuDevice() {
  if (gpuDev) return gpuDev;
  if (typeof navigator === 'undefined' || !navigator.gpu) return null;
  const ad = await navigator.gpu.requestAdapter({ powerPreference: 'high-performance' }); if (!ad) return null;
  const lim = {}; for (const k of ['maxStorageBufferBindingSize', 'maxBufferSize']) if (ad.limits[k]) lim[k] = ad.limits[k];
  gpuDev = await ad.requestDevice({ requiredLimits: lim });
  gpuDev.lost.then(() => { gpuDev = null; });
  gpuDev._name = (ad.info && (ad.info.description || ad.info.vendor)) || 'WebGPU';
  return gpuDev;
}
/* maps: array of Float32Array(nPts); tests: map indices; comps: flat nTest×K; sig: per map. Chunked over points. */
async function zmapsGPU(maps, nPts, tests, comps, K, sig, progress, trim) {
  if (K > 64) throw new Error('at most 64 comparators on the GPU');
  const dev = await gpuDevice(); if (!dev) return null;
  const nMaps = maps.length, nT = tests.length;
  const maxBind = Math.min(dev.limits.maxStorageBufferBindingSize, dev.limits.maxBufferSize);
  const perPt = 4 * Math.max(nMaps, nT);
  let chunk = Math.max(1024, Math.floor(maxBind / perPt / 2));
  chunk = Math.min(chunk, nPts);
  const mod = dev.createShaderModule({ code: WGSL_Z });
  const pipe = dev.createComputePipeline({ layout: 'auto', compute: { module: mod, entryPoint: 'main' } });
  const sbuf = (arr, usage) => { const b = dev.createBuffer({ size: Math.max(16, arr.byteLength), usage: usage | GPUBufferUsage.COPY_DST }); dev.queue.writeBuffer(b, 0, arr); return b; };
  const compsB = sbuf(Uint32Array.from(comps), GPUBufferUsage.STORAGE), testsB = sbuf(Uint32Array.from(tests), GPUBufferUsage.STORAGE), sigB = sbuf(Float32Array.from(sig), GPUBufferUsage.STORAGE);
  const Z = tests.map(() => new Float32Array(nPts)), M = tests.map(() => new Float32Array(nPts));
  for (let p0 = 0; p0 < nPts; p0 += chunk) {
    const np = Math.min(chunk, nPts - p0);
    const packed = new Float32Array(nMaps * np);
    for (let m = 0; m < nMaps; m++) packed.set(maps[m].subarray(p0, p0 + np), m * np);
    const mapsB = sbuf(packed, GPUBufferUsage.STORAGE);
    const outSize = 4 * nT * np;
    const zB = dev.createBuffer({ size: outSize, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC }), mB = dev.createBuffer({ size: outSize, usage: GPUBufferUsage.STORAGE | GPUBufferUsage.COPY_SRC });
    const uni = dev.createBuffer({ size: 32, usage: GPUBufferUsage.UNIFORM | GPUBufferUsage.COPY_DST }); const ub = new ArrayBuffer(32); new Uint32Array(ub, 0, 4).set([np, nT, K, nMaps]); new Float32Array(ub, 16, 1)[0] = trim || 0; dev.queue.writeBuffer(uni, 0, ub);
    const bg = dev.createBindGroup({ layout: pipe.getBindGroupLayout(0), entries: [mapsB, compsB, testsB, sigB, zB, mB, uni].map((b, i) => ({ binding: i, resource: { buffer: b } })) });
    const enc = dev.createCommandEncoder(), pass = enc.beginComputePass();
    pass.setPipeline(pipe); pass.setBindGroup(0, bg); pass.dispatchWorkgroups(Math.ceil(np / 128), nT); pass.end();
    const rz = dev.createBuffer({ size: outSize, usage: GPUBufferUsage.MAP_READ | GPUBufferUsage.COPY_DST }), rm = dev.createBuffer({ size: outSize, usage: GPUBufferUsage.MAP_READ | GPUBufferUsage.COPY_DST });
    enc.copyBufferToBuffer(zB, 0, rz, 0, outSize); enc.copyBufferToBuffer(mB, 0, rm, 0, outSize);
    dev.queue.submit([enc.finish()]);
    await rz.mapAsync(GPUMapMode.READ); await rm.mapAsync(GPUMapMode.READ);
    const az = new Float32Array(rz.getMappedRange()), am = new Float32Array(rm.getMappedRange());
    for (let t = 0; t < nT; t++) { Z[t].set(az.subarray(t * np, (t + 1) * np), p0); M[t].set(am.subarray(t * np, (t + 1) * np), p0); }
    rz.unmap(); rm.unmap(); [mapsB, zB, mB, uni, rz, rm].forEach((b) => b.destroy());
    if (progress) progress(Math.min(1, (p0 + np) / nPts));
  }
  [compsB, testsB, sigB].forEach((b) => b.destroy());
  return { Z, M, backend: 'GPU · ' + dev._name };
}

// ------------------------------------------------------------------ events
/* clusters of z ≥ zcut (6-connected on the grid); kept when peak ≥ zpeak and volume ≥ vmin */
function findEvents(z, grid, o) {
  const { n, h, mask, boxIdx, pts } = grid, P = grid.P, seen = new Uint8Array(P), out = [], vox = h * h * h;
  const nb = [1, -1, n[0], -n[0], n[0] * n[1], -n[0] * n[1]];
  for (let p = 0; p < P; p++) {
    if (seen[p] || z[p] < o.zcut) continue;
    const stack = [p], members = []; seen[p] = 1;
    while (stack.length) {
      const q = stack.pop(); members.push(q);
      const b = boxIdx[q];
      for (const d of nb) { const b2 = b + d; if (b2 < 0 || b2 >= mask.length) continue; const q2 = mask[b2]; if (q2 < 0 || seen[q2] || z[q2] < o.zcut) continue; seen[q2] = 1; stack.push(q2); }
    }
    let peak = -Infinity, zsum = 0, cx = 0, cy = 0, cz = 0, wsum = 0, pk = members[0];
    for (const q of members) { const v = z[q]; if (v > peak) { peak = v; pk = q; } zsum += v; const w = v - o.zcut + 0.1; wsum += w; cx += w * pts[3 * q]; cy += w * pts[3 * q + 1]; cz += w * pts[3 * q + 2]; }
    const vol = members.length * vox;
    if (peak < o.zpeak || vol < o.vmin) continue;
    out.push({ members, peak, zmean: zsum / members.length, vol, zint: (zsum - o.zcut * members.length) * vox, centroid: [cx / wsum, cy / wsum, cz / wsum], peakPos: [pts[3 * pk], pts[3 * pk + 1], pts[3 * pk + 2]] });
  }
  // nearby clusters of one event are merged (PanDDA joins blobs closer than a few Å)
  out.sort((a, b) => b.peak - a.peak);
  const merged = [];
  for (const e of out) {
    const m = merged.find((x) => Math.hypot(x.centroid[0] - e.centroid[0], x.centroid[1] - e.centroid[1], x.centroid[2] - e.centroid[2]) < (o.mergeDist || 4));
    if (m) { const wa = m.zint + 1e-6, wb = e.zint + 1e-6; m.centroid = [0, 1, 2].map((q) => (m.centroid[q] * wa + e.centroid[q] * wb) / (wa + wb)); m.members = m.members.concat(e.members); m.vol += e.vol; m.zint += e.zint; m.nBlobs = (m.nBlobs || 1) + 1; } else merged.push(Object.assign({ nBlobs: 1 }, e));
  }
  return merged;
}
/* background density correction: BDC where the local correlation of the event map with μ falls furthest below the global */
function estimateBDC(x, mu, local, step) {
  let best = { bdc: 0, diff: -Infinity, local: null, global: null }, curve = [];
  const g = [], sub = step || 7;
  for (let i = 0; i < x.length; i += sub) g.push(i);
  for (let k = 0; k <= 48; k++) {
    const b = +(k * 0.02).toFixed(2); if (b > 0.96) break;
    const s = 1 / (1 - b);
    const corr = (idx) => { let sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0, n = 0; for (const i of idx) { const e = (x[i] - b * mu[i]) * s, m = mu[i]; sa += e; sb += m; saa += e * e; sbb += m * m; sab += e * m; n++; } const va = saa - sa * sa / n, vb = sbb - sb * sb / n; return va > 0 && vb > 0 ? (sab - sa * sb / n) / Math.sqrt(va * vb) : 0; };
    const cl = corr(local), cg = corr(g), diff = cg - cl;
    curve.push([b, cl, cg]);
    if (diff > best.diff) best = { bdc: b, diff, local: cl, global: cg };
  }
  best.curve = curve;
  return best;
}
/* points of the grid within r Å of the event members (the region the BDC is judged on) */
function regionAround(members, grid, r) {
  const { n, h, mask, boxIdx } = grid, R = Math.ceil(r / h), set = new Set();
  for (const q of members) {
    const b = boxIdx[q], i0 = b % n[0], j0 = Math.floor(b / n[0]) % n[1], k0 = Math.floor(b / (n[0] * n[1]));
    for (let dk = -R; dk <= R; dk++) for (let dj = -R; dj <= R; dj++) for (let di = -R; di <= R; di++) {
      if (di * di + dj * dj + dk * dk > R * R) continue;
      const i = i0 + di, j = j0 + dj, k = k0 + dk; if (i < 0 || j < 0 || k < 0 || i >= n[0] || j >= n[1] || k >= n[2]) continue;
      const p = mask[i + n[0] * (j + n[1] * k)]; if (p >= 0) set.add(p);
    }
  }
  return Array.from(set);
}
/* box of the grid around a centre (for the viewer and the CCP4 export): x, μ and z as Int16 (×1000 σ) */
function boxAround(grid, centre, r, arrays) {
  const { n, h, mask, origin } = grid;
  const lo = [0, 1, 2].map((k) => Math.max(0, Math.floor((centre[k] - r - origin[k]) / h))), hi = [0, 1, 2].map((k) => Math.min(n[k] - 1, Math.ceil((centre[k] + r - origin[k]) / h)));
  const bn = [0, 1, 2].map((k) => hi[k] - lo[k] + 1), tot = bn[0] * bn[1] * bn[2];
  const outs = arrays.map(() => new Int16Array(tot));
  const inMask = new Uint8Array(tot);
  for (let k = 0; k < bn[2]; k++) for (let j = 0; j < bn[1]; j++) for (let i = 0; i < bn[0]; i++) {
    const p = mask[(lo[0] + i) + n[0] * ((lo[1] + j) + n[1] * (lo[2] + k))], o = i + bn[0] * (j + bn[1] * k);
    if (p < 0) continue; inMask[o] = 1;
    arrays.forEach((a, m) => { outs[m][o] = Math.max(-32767, Math.min(32767, Math.round(a[p] * 1000))); });
  }
  return { origin: [0, 1, 2].map((k) => origin[k] + lo[k] * h), n: bn, h, data: outs, inMask };
}

// ------------------------------------------------------------------ worker dispatch
async function dispatch(d, post) {
  try {
    if (d.kind === 'sample') {
      const r = sampleDataset(d);
      post({ type: 'done', map: r.map, B: r.B, grid: r.grid }, [r.map.buffer]);
    } else if (d.kind === 'zmaps') {
      let res = null;
      if (d.dev === 'gpu') { try { res = await zmapsGPU(d.maps, d.nPts, d.tests, d.comps, d.K, d.sig, (f) => post({ type: 'progress', f }), d.trim); } catch (e) { post({ type: 'log', m: 'GPU failed (' + e.message + '); using the CPU.' }); res = null; } }
      if (!res) { res = zmapsCPU(d.maps, d.nPts, d.tests, d.comps, d.K, d.sig, d.trim); res.backend = 'CPU'; }
      post({ type: 'done', Z: res.Z, M: res.M, backend: res.backend }, res.Z.map((a) => a.buffer).concat(res.M.map((a) => a.buffer)));
    } else if (d.kind === 'fit') {
      const r = EV.fitLigand(d);
      post({ type: 'done', fit: r });
    } else throw new Error('unknown job ' + d.kind);
  } catch (err) { post({ type: 'error', message: err && err.message ? err.message : String(err), stack: err && err.stack }); }
}

Object.assign(EV, { parseAtoms, caList, pdbHeader, superpose, apply, invert, alignToReference, buildGrid, mapColumns, shellMeans, sampleDataset, correlation, normInv, qqSigma, pointStats, zmapsCPU, zmapsGPU, gpuDevice, findEvents, estimateBDC, regionAround, boxAround, dispatch, WGSL_Z });
if (typeof module !== 'undefined' && module.exports) module.exports = EV;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

;
/* Sextant Events — ligand fitting into event maps. Echo Life Sciences.
 * A ligand conformer (SDF/MOL, a restraint CIF with coordinates, or a HETATM group of a PDB file) is placed in the
 * event map of an event: starting centres (event centroid, Z peak, event-map peaks) × super-Fibonacci rotations ×
 * random torsions, then stochastic local refinement of position, orientation and torsions. The objective is the mean
 * event-map density at the atoms (capped), with penalties for clashes with the model, with itself, and for leaving
 * the event. The best pose is scored by the real-space correlation between its Gaussian-atom density and the event
 * map (RSCC), the fraction of atoms inside the event-map contour and the mean Z at the atoms. */
(function (root) {
'use strict';
const EV = root.EV || (root.EV = {});
const LIG_VERSION = '0.1.1.0';
const AMINO = new Set(['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE', 'LEU', 'LYS', 'MET', 'MSE', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL', 'SEC', 'PYL', 'DA', 'DC', 'DG', 'DT', 'A', 'C', 'G', 'U', 'HOH', 'WAT', 'DOD', 'H2O']);
const ATOMIC_Z = { C: 6, N: 7, O: 8, F: 9, P: 15, S: 16, CL: 17, BR: 35, I: 53, B: 5, SI: 14, SE: 34, NA: 11, MG: 12, K: 19, CA: 20, ZN: 30, FE: 26, MN: 25, CU: 29, CO: 27, NI: 28 };
const BIG = new Set(['S', 'P', 'CL', 'BR', 'I', 'SE', 'SI']);

// ------------------------------------------------------------------ small helpers
function elementOf(sym, name) {
  let e = String(sym || '').trim().toUpperCase().replace(/[^A-Z]/g, '');
  if (e && e !== 'X') return e.length > 2 ? e.slice(0, 2) : e;
  const n = String(name || '').trim().toUpperCase().replace(/[^A-Z]/g, '');
  if (!n) return 'C';
  if (/^(CL|BR|SE|SI|NA|MG|ZN|FE|MN|CU|CO|NI)/.test(n) && n.length >= 2 && ATOMIC_Z[n.slice(0, 2)]) return n.slice(0, 2);
  return n[0];
}
function cifTok(line) {
  const out = []; let i = 0;
  while (i < line.length) {
    while (i < line.length && /\s/.test(line[i])) i++;
    if (i >= line.length) break;
    const q = line[i];
    if (q === "'" || q === '"') { let j = i + 1; while (j < line.length && !(line[j] === q && (j + 1 >= line.length || /\s/.test(line[j + 1])))) j++; out.push(line.slice(i + 1, j)); i = j + 1; }
    else { let j = i; while (j < line.length && !/\s/.test(line[j])) j++; out.push(line.slice(i, j)); i = j; }
  }
  return out;
}
/* every loop_ whose keys start with `cat.` -> array of row objects (keys without the category) */
function cifLoop(lines, cat) {
  const rows = [];
  for (let i = 0; i < lines.length; i++) {
    if (lines[i].trim() !== 'loop_' || !(lines[i + 1] || '').trim().startsWith(cat + '.')) continue;
    const keys = []; let j = i + 1;
    while (j < lines.length && lines[j].trim().startsWith(cat + '.')) { keys.push(lines[j].trim().slice(cat.length + 1).split(/\s/)[0]); j++; }
    let buf = [];
    for (; j < lines.length; j++) {
      const t = lines[j]; const tt = t.trim();
      if (!tt) continue;
      if (tt === '#' || tt.startsWith('loop_') || tt.startsWith('_') || tt.startsWith('data_')) break;
      if (t.startsWith(';')) { buf.push(tt.slice(1)); continue; }
      buf = buf.concat(cifTok(tt));
      while (buf.length >= keys.length) { const f = buf.splice(0, keys.length), o = {}; keys.forEach((k, q) => (o[k] = f[q])); rows.push(o); }
    }
    if (rows.length) return rows;
    i = j - 1;
  }
  return rows;
}
const num = (v) => { const f = parseFloat(v); return isFinite(f) ? f : NaN; };

// ------------------------------------------------------------------ parsers -> { code, title, source, atoms: [{name, el, p}], bonds: [[i, j, order]] }
function parseMolBlock(text, fname) {
  const lines = text.split(/\r?\n/);
  if (lines.length < 4) return null;
  const title = (lines[0] || '').trim(), counts = lines[3] || '';
  const atoms = [], bonds = [];
  if (/V3000/.test(counts)) {
    let mode = '';
    for (const l of lines.slice(4)) {
      const t = l.trim();
      if (/^M\s+V30\s+BEGIN\s+ATOM/i.test(t)) { mode = 'a'; continue; }
      if (/^M\s+V30\s+BEGIN\s+BOND/i.test(t)) { mode = 'b'; continue; }
      if (/^M\s+V30\s+END/i.test(t)) { mode = ''; continue; }
      if (/^M\s+END/i.test(t) || t === '$$$$') break;
      const f = t.replace(/^M\s+V30\s+/i, '').split(/\s+/);
      if (mode === 'a' && f.length >= 5) atoms.push({ idx: +f[0], name: f[1] + f[0], el: elementOf(f[1]), p: [num(f[2]), num(f[3]), num(f[4])] });
      else if (mode === 'b' && f.length >= 4) bonds.push([+f[2], +f[3], +f[1]]);
    }
    const idx = new Map(atoms.map((a, i) => [a.idx, i]));
    return finish({ code: '', title, source: fname, atoms, bonds: bonds.map((b) => [idx.get(b[0]), idx.get(b[1]), b[2]]) });
  }
  const na = parseInt(counts.slice(0, 3), 10), nb = parseInt(counts.slice(3, 6), 10);
  if (!(na > 0)) return null;
  for (let i = 0; i < na; i++) { const l = lines[4 + i] || ''; const sym = l.slice(31, 34).trim() || l.trim().split(/\s+/)[3]; atoms.push({ name: sym + (i + 1), el: elementOf(sym), p: [num(l.slice(0, 10)), num(l.slice(10, 20)), num(l.slice(20, 30))] }); }
  for (let i = 0; i < (nb || 0); i++) { const l = lines[4 + na + i] || ''; const a = parseInt(l.slice(0, 3), 10) - 1, b = parseInt(l.slice(3, 6), 10) - 1, o = parseInt(l.slice(6, 9), 10) || 1; if (a >= 0 && b >= 0) bonds.push([a, b, o]); }
  return finish({ code: '', title, source: fname, atoms, bonds });
}
function parseChemCompCif(text, fname) {
  const lines = text.split(/\r?\n/);
  const A = cifLoop(lines, '_chem_comp_atom');
  if (!A.length) return null;
  const coordSets = [['x', 'y', 'z'], ['model_Cartn_x', 'model_Cartn_y', 'model_Cartn_z'], ['pdbx_model_Cartn_x_ideal', 'pdbx_model_Cartn_y_ideal', 'pdbx_model_Cartn_z_ideal']];
  let cs = coordSets.find((c) => A.some((r) => isFinite(num(r[c[0]])) && isFinite(num(r[c[1]])) && isFinite(num(r[c[2]]))));
  if (!cs) return null;
  const code = (A[0].comp_id || '').trim();
  const atoms = A.map((r) => ({ name: r.atom_id, el: elementOf(r.type_symbol, r.atom_id), p: [num(r[cs[0]]), num(r[cs[1]]), num(r[cs[2]])] }));
  const idx = new Map(atoms.map((a, i) => [a.name, i]));
  const ORD = { SING: 1, DOUB: 2, TRIP: 3, AROM: 4, SINGLE: 1, DOUBLE: 2, TRIPLE: 3, AROMATIC: 4, DELOC: 4, DELOCALIZED: 4, METAL: 1 };
  const bonds = cifLoop(lines, '_chem_comp_bond').map((r) => [idx.get(r.atom_id_1), idx.get(r.atom_id_2), ORD[String(r.value_order || r.type || 'SING').toUpperCase()] || 1]).filter((b) => b[0] != null && b[1] != null);
  let title = '';
  const cc = cifLoop(lines, '_chem_comp'); if (cc.length) title = cc[0].name || '';
  const m = /_chem_comp\.name\s+(.+)/.exec(text); if (!title && m) title = cifTok(m[1].trim())[0] || '';
  return finish({ code, title, source: fname, atoms, bonds });
}
/* PDB / mmCIF coordinate file: the largest non-polymer, non-water residue (a ligand.pdb or a PanDDA model) */
function parseLigandPdb(text, fname) {
  const groups = new Map();
  const add = (key, resName, name, el, p) => { if (!groups.has(key)) groups.set(key, { resName, atoms: [] }); groups.get(key).atoms.push({ name, el, p }); };
  if (/_atom_site\./.test(text) && /^\s*data_/m.test(text)) {
    const rows = cifLoop(text.split(/\r?\n/), '_atom_site');
    for (const r of rows) {
      const rn = r.auth_comp_id || r.label_comp_id || '', alt = r.label_alt_id;
      if (alt && alt !== '.' && alt !== '?' && alt !== 'A') continue;
      add((r.auth_asym_id || r.label_asym_id || '') + '|' + (r.auth_seq_id || r.label_seq_id || '') + '|' + rn, rn, r.auth_atom_id || r.label_atom_id, elementOf(r.type_symbol, r.auth_atom_id || r.label_atom_id), [num(r.Cartn_x), num(r.Cartn_y), num(r.Cartn_z)]);
    }
  } else {
    for (const l of text.split(/\r?\n/)) {
      if (!(l.startsWith('HETATM') || l.startsWith('ATOM  '))) continue;
      const alt = l[16]; if (alt !== ' ' && alt !== 'A' && alt !== '1') continue;
      const rn = l.slice(17, 20).trim(), name = l.slice(12, 16).trim();
      add(l[21] + '|' + l.slice(22, 27).trim() + '|' + rn, rn, name, elementOf(l.slice(76, 78), name), [num(l.slice(30, 38)), num(l.slice(38, 46)), num(l.slice(46, 54))]);
    }
  }
  const cand = [...groups.values()].filter((g) => !AMINO.has(g.resName)).map((g) => ({ g, n: g.atoms.filter((a) => a.el !== 'H' && a.el !== 'D').length })).filter((x) => x.n >= 3).sort((a, b) => b.n - a.n);
  if (!cand.length) return null;
  const g = cand[0].g;
  return finish({ code: g.resName, title: '', source: fname, atoms: g.atoms, bonds: null });
}
/* drop hydrogens and bad coordinates, bonds by distance when none are given, renumber */
function finish(l) {
  const keep = l.atoms.map((a, i) => (a.el !== 'H' && a.el !== 'D' && a.p.every((v) => isFinite(v))) ? i : -1);
  const map = new Map(); const atoms = [];
  keep.forEach((k, i) => { if (k >= 0) { map.set(i, atoms.length); atoms.push({ name: l.atoms[i].name || (l.atoms[i].el + (atoms.length + 1)), el: l.atoms[i].el, p: l.atoms[i].p.slice() }); } });
  if (atoms.length < 3) return null;
  let bonds = [];
  if (l.bonds && l.bonds.length) bonds = l.bonds.filter((b) => map.has(b[0]) && map.has(b[1]) && b[0] !== b[1]).map((b) => [map.get(b[0]), map.get(b[1]), b[2] || 1]);
  if (!bonds.length) {
    for (let i = 0; i < atoms.length; i++) for (let j = i + 1; j < atoms.length; j++) {
      const a = atoms[i], b = atoms[j], cut = (BIG.has(a.el) || BIG.has(b.el)) ? 2.25 : 1.95;
      const d = Math.hypot(a.p[0] - b.p[0], a.p[1] - b.p[1], a.p[2] - b.p[2]);
      if (d > 0.6 && d <= cut) bonds.push([i, j, 0]); // order unknown
    }
  }
  // unique names (the PDB export needs them)
  const seen = new Set(); atoms.forEach((a) => { let n = String(a.name).toUpperCase().slice(0, 4); for (let k = 2; seen.has(n); k++) n = (a.el + k).slice(0, 4); seen.add(n); a.name = n; });
  const flat = atoms.every((a) => Math.abs(a.p[2] - atoms[0].p[2]) < 1e-3);
  return { code: (l.code || '').toUpperCase().slice(0, 3) || 'LIG', title: l.title || '', source: l.source || '', atoms, bonds, flat, n: atoms.length, version: LIG_VERSION };
}
/* any supported file; `name` decides the parser, with content sniffing as a fallback */
function parseLigand(name, text) {
  const ext = (String(name).toLowerCase().match(/\.([a-z0-9]+)$/) || [])[1] || '';
  let out = null;
  try {
    if (ext === 'sdf' || ext === 'mol' || ext === 'sd' || ext === 'mdl') out = parseMolBlock(text, name);
    else if (ext === 'cif' || ext === 'mmcif') out = /_chem_comp_atom\./.test(text) ? parseChemCompCif(text, name) : parseLigandPdb(text, name);
    else if (ext === 'pdb' || ext === 'ent') out = parseLigandPdb(text, name);
    else if (/_chem_comp_atom\./.test(text)) out = parseChemCompCif(text, name);
    else if (/^(HETATM|ATOM  )/m.test(text)) out = parseLigandPdb(text, name);
    else if (/V2000|V3000/.test(text)) out = parseMolBlock(text, name);
  } catch (e) { out = null; }
  if (out && !out.code && ext) out.code = 'LIG';
  return out;
}

// ------------------------------------------------------------------ topology: rings, torsions, non-bonded pairs
function topology(lig) {
  const n = lig.atoms.length, adj = Array.from({ length: n }, () => []);
  for (const [i, j] of lig.bonds) { if (!adj[i].includes(j)) adj[i].push(j); if (!adj[j].includes(i)) adj[j].push(i); }
  // topological distances (capped at 9)
  const D = new Uint8Array(n * n).fill(9);
  for (let s = 0; s < n; s++) { const q = [s]; D[s * n + s] = 0; while (q.length) { const u = q.shift(), du = D[s * n + u]; if (du >= 8) continue; for (const v of adj[u]) if (D[s * n + v] === 9) { D[s * n + v] = du + 1; q.push(v); } } }
  const reach = (a, b, skipI, skipJ) => { // b reachable from a without the bond skipI-skipJ
    const seen = new Uint8Array(n), st = [a]; seen[a] = 1;
    while (st.length) { const u = st.pop(); if (u === b) return true; for (const v of adj[u]) { if ((u === skipI && v === skipJ) || (u === skipJ && v === skipI) || seen[v]) continue; seen[v] = 1; st.push(v); } }
    return false;
  };
  const torsions = [];
  for (const [i, j, order] of lig.bonds) {
    if (adj[i].length < 2 || adj[j].length < 2) continue;      // terminal bond: nothing to rotate
    if (order === 2 || order === 3 || order === 4) continue;    // double, triple, aromatic / delocalised
    if (reach(i, j, i, j)) continue;                            // ring bond
    // side of j without the bond
    const side = new Uint8Array(n), st = [j]; side[j] = 1;
    while (st.length) { const u = st.pop(); for (const v of adj[u]) { if ((u === j && v === i) || side[v]) continue; side[v] = 1; st.push(v); } }
    let moving = [], nside = 0; for (let k = 0; k < n; k++) if (side[k]) nside++;
    if (nside * 2 > n) { for (let k = 0; k < n; k++) if (!side[k] && k !== i) moving.push(k); torsions.push({ a: j, b: i, moving }); }
    else { for (let k = 0; k < n; k++) if (side[k] && k !== j) moving.push(k); torsions.push({ a: i, b: j, moving }); }
  }
  const pairs = []; for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) if (D[i * n + j] >= 4) pairs.push(i, j);
  return { adj, torsions, pairs: new Int32Array(pairs), nTor: torsions.length };
}

// ------------------------------------------------------------------ geometry
function quatMul(a, b) { return [a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3], a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2], a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1], a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]]; }
function quatAxis(axis, ang) { const s = Math.sin(ang / 2), l = Math.hypot(axis[0], axis[1], axis[2]) || 1; return [Math.cos(ang / 2), axis[0] / l * s, axis[1] / l * s, axis[2] / l * s]; }
function quatMat(q) { const [w, x, y, z] = q; return [1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y), 2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x), 2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)]; }
function rotateAbout(out, idx, a, b, ang) { // Rodrigues about the axis through atoms a, b
  const ax = out[3 * b] - out[3 * a], ay = out[3 * b + 1] - out[3 * a + 1], az = out[3 * b + 2] - out[3 * a + 2], l = Math.hypot(ax, ay, az) || 1, kx = ax / l, ky = ay / l, kz = az / l;
  const c = Math.cos(ang), s = Math.sin(ang), ox = out[3 * a], oy = out[3 * a + 1], oz = out[3 * a + 2];
  for (const i of idx) {
    const vx = out[3 * i] - ox, vy = out[3 * i + 1] - oy, vz = out[3 * i + 2] - oz, kd = kx * vx + ky * vy + kz * vz;
    const cx = ky * vz - kz * vy, cy = kz * vx - kx * vz, cz = kx * vy - ky * vx;
    out[3 * i] = ox + vx * c + cx * s + kx * kd * (1 - c); out[3 * i + 1] = oy + vy * c + cy * s + ky * kd * (1 - c); out[3 * i + 2] = oz + vz * c + cz * s + kz * kd * (1 - c);
  }
}
/* coordinates of a pose: torsions on the centred base conformer, then rotation q and translation t */
function poseCoords(base, top, pose, out) {
  const n = base.length / 3;
  out.set(base);
  for (let k = 0; k < top.torsions.length; k++) if (pose.tor[k]) rotateAbout(out, top.torsions[k].moving, top.torsions[k].a, top.torsions[k].b, pose.tor[k]);
  // recentre (torsions move the centroid a little), then rigid body
  let cx = 0, cy = 0, cz = 0; for (let i = 0; i < n; i++) { cx += out[3 * i]; cy += out[3 * i + 1]; cz += out[3 * i + 2]; } cx /= n; cy /= n; cz /= n;
  const R = quatMat(pose.q);
  for (let i = 0; i < n; i++) {
    const x = out[3 * i] - cx, y = out[3 * i + 1] - cy, z = out[3 * i + 2] - cz;
    out[3 * i] = R[0] * x + R[1] * y + R[2] * z + pose.t[0]; out[3 * i + 1] = R[3] * x + R[4] * y + R[5] * z + pose.t[1]; out[3 * i + 2] = R[6] * x + R[7] * y + R[8] * z + pose.t[2];
  }
  return out;
}
/* trilinear interpolation on the event box (0 outside) */
function makeInterp(box, arr) {
  const [nx, ny, nz] = box.n, h = box.h, o = box.origin;
  return (x, y, z) => {
    const fx = (x - o[0]) / h, fy = (y - o[1]) / h, fz = (z - o[2]) / h;
    const i = Math.floor(fx), j = Math.floor(fy), k = Math.floor(fz);
    if (i < 0 || j < 0 || k < 0 || i >= nx - 1 || j >= ny - 1 || k >= nz - 1) return 0;
    const tx = fx - i, ty = fy - j, tz = fz - k, b = i + nx * (j + ny * k);
    const c00 = arr[b] * (1 - tx) + arr[b + 1] * tx, c10 = arr[b + nx] * (1 - tx) + arr[b + nx + 1] * tx;
    const c01 = arr[b + nx * ny] * (1 - tx) + arr[b + nx * ny + 1] * tx, c11 = arr[b + nx * ny + nx] * (1 - tx) + arr[b + nx * ny + nx + 1] * tx;
    return (c00 * (1 - ty) + c10 * ty) * (1 - tz) + (c01 * (1 - ty) + c11 * ty) * tz;
  };
}
/* separable Gaussian blur of a box array (σ in grid units) */
function blur(arr, n, sig) {
  const r = Math.max(1, Math.ceil(2.5 * sig)), k = new Float32Array(2 * r + 1); let ks = 0;
  for (let i = -r; i <= r; i++) { k[i + r] = Math.exp(-i * i / (2 * sig * sig)); ks += k[i + r]; } for (let i = 0; i < k.length; i++) k[i] /= ks;
  let a = Float32Array.from(arr), b = new Float32Array(arr.length);
  const [nx, ny, nz] = n, strides = [1, nx, nx * ny];
  for (let ax = 0; ax < 3; ax++) {
    const st = strides[ax], len = n[ax];
    for (let kz = 0; kz < nz; kz++) for (let jy = 0; jy < ny; jy++) for (let ix = 0; ix < nx; ix++) {
      const idx = ix + nx * (jy + ny * kz), pos = ax === 0 ? ix : ax === 1 ? jy : kz; let s = 0;
      for (let d = -r; d <= r; d++) { const p = pos + d; if (p < 0 || p >= len) continue; s += k[d + r] * a[idx + d * st]; }
      b[idx] = s;
    }
    const t = a; a = b; b = t;
  }
  return a;
}
function mulberry32(seed) { let a = seed >>> 0; return () => { a = (a + 0x6D2B79F5) >>> 0; let t = a; t = Math.imul(t ^ (t >>> 15), t | 1); t ^= t + Math.imul(t ^ (t >>> 7), t | 61); return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
function superFib(n) { const phi = Math.SQRT2, psi = 1.533751168755204288118041, out = [], N = 2 * n; for (let i = 0; i < N; i++) { const s = i + 0.5, r = Math.sqrt(s / N), R = Math.sqrt(1 - s / N), a = 2 * Math.PI * s / phi, b = 2 * Math.PI * s / psi, w = R * Math.cos(b); if (w < 0) continue; out.push([w, r * Math.sin(a), r * Math.cos(a), R * Math.sin(b)]); } return out; }

// ------------------------------------------------------------------ the fit
/* job: { box {origin, n, h, data [x, mu, z] (Int16 ×1000), inMask}, bdc, lig, prot (Float32Array xyz of model heavy atoms
 *        near the event), centroid, peakPos, res (Å), level (event-map contour, σ), nRot, seed, maxTime (ms) } */
function fitLigand(job) {
  const T0 = Date.now();
  const box = job.box, lig = job.lig, bdc = Math.min(0.95, job.bdc || 0), sInv = 1 / (1 - bdc);
  const tot = box.n[0] * box.n[1] * box.n[2];
  const E = new Float32Array(tot), Z = new Float32Array(tot);
  for (let i = 0; i < tot; i++) if (box.inMask[i]) { E[i] = (box.data[0][i] - bdc * box.data[1][i]) / 1000 * sInv; Z[i] = box.data[2][i] / 1000; }
  const eAt = makeInterp(box, E), zAt = makeInterp(box, Z);
  // a blurred event map (σ 1 Å) for the coarse stages: the sharp map at high resolution has basins narrower than the search steps
  const Es = blur(E, box.n, 1.0 / box.h), esAt = makeInterp(box, Es);
  const top = topology(lig), n = lig.atoms.length;
  // centred base conformer
  const base = new Float64Array(3 * n); let cx = 0, cy = 0, cz = 0;
  lig.atoms.forEach((a, i) => { cx += a.p[0]; cy += a.p[1]; cz += a.p[2]; }); cx /= n; cy /= n; cz /= n;
  lig.atoms.forEach((a, i) => { base[3 * i] = a.p[0] - cx; base[3 * i + 1] = a.p[1] - cy; base[3 * i + 2] = a.p[2] - cz; });
  let radius = 0; for (let i = 0; i < n; i++) radius = Math.max(radius, Math.hypot(base[3 * i], base[3 * i + 1], base[3 * i + 2]));
  // model atoms near the event, on a hash for the clash term
  const prot = job.prot || new Float32Array(0), np = prot.length / 3, G = 3.2, ph = new Map();
  const pk = (x, y, z) => Math.floor(x / G) + ',' + Math.floor(y / G) + ',' + Math.floor(z / G);
  for (let i = 0; i < np; i++) { const k = pk(prot[3 * i], prot[3 * i + 1], prot[3 * i + 2]); if (!ph.has(k)) ph.set(k, []); ph.get(k).push(i); }
  const CLASH = 3.1, CLASH2 = CLASH * CLASH;
  const clashOf = (xyz) => { // Σ (3.1 − d)² over model atoms closer than 3.1 Å
    let s = 0;
    for (let i = 0; i < n; i++) {
      const x = xyz[3 * i], y = xyz[3 * i + 1], z = xyz[3 * i + 2], gx = Math.floor(x / G), gy = Math.floor(y / G), gz = Math.floor(z / G);
      for (let a = -1; a <= 1; a++) for (let b = -1; b <= 1; b++) for (let c = -1; c <= 1; c++) {
        const L = ph.get((gx + a) + ',' + (gy + b) + ',' + (gz + c)); if (!L) continue;
        for (const q of L) { const d2 = (prot[3 * q] - x) ** 2 + (prot[3 * q + 1] - y) ** 2 + (prot[3 * q + 2] - z) ** 2; if (d2 < CLASH2) { const d = CLASH - Math.sqrt(d2); s += d * d; } }
      }
    }
    return s;
  };
  const selfOf = (xyz) => { let s = 0; const P = top.pairs; for (let k = 0; k < P.length; k += 2) { const i = P[k], j = P[k + 1]; const d2 = (xyz[3 * i] - xyz[3 * j]) ** 2 + (xyz[3 * i + 1] - xyz[3 * j + 1]) ** 2 + (xyz[3 * i + 2] - xyz[3 * j + 2]) ** 2; if (d2 < 9) { const d = 3 - Math.sqrt(d2); s += d * d; } } return s; };
  const C0 = job.centroid, CAP = 4.5, WC = 1.2, WS = 1.5, WD = 0.15, LEASH = 3.5 + 0.35 * radius;
  const buf = new Float64Array(3 * n);
  let mapAt = esAt;
  const objective = (pose) => {
    poseCoords(base, top, pose, buf);
    let s = 0; for (let i = 0; i < n; i++) s += Math.min(CAP, mapAt(buf[3 * i], buf[3 * i + 1], buf[3 * i + 2]));
    const dc = Math.hypot(pose.t[0] - C0[0], pose.t[1] - C0[1], pose.t[2] - C0[2]), leash = Math.max(0, dc - LEASH);
    return s / n - WC * clashOf(buf) / n - WS * selfOf(buf) / n - WD * leash * leash;
  };
  // starting centres: event centroid, Z peak and the strongest event-map peaks within 5 Å of the centroid
  const centres = [C0.slice()];
  if (job.peakPos && Math.hypot(job.peakPos[0] - C0[0], job.peakPos[1] - C0[1], job.peakPos[2] - C0[2]) > 1.0) centres.push(job.peakPos.slice());
  const peaks = [];
  for (let k = 1; k < box.n[2] - 1; k++) for (let j = 1; j < box.n[1] - 1; j++) for (let i = 1; i < box.n[0] - 1; i++) {
    const b = i + box.n[0] * (j + box.n[1] * k), v = E[b]; if (v < 1.5) continue;
    const p = [box.origin[0] + i * box.h, box.origin[1] + j * box.h, box.origin[2] + k * box.h]; if (Math.hypot(p[0] - C0[0], p[1] - C0[1], p[2] - C0[2]) > 5) continue;
    if (v >= E[b - 1] && v >= E[b + 1] && v >= E[b - box.n[0]] && v >= E[b + box.n[0]] && v >= E[b - box.n[0] * box.n[1]] && v >= E[b + box.n[0] * box.n[1]]) peaks.push({ v, p });
  }
  peaks.sort((a, b) => b.v - a.v);
  for (const pk2 of peaks) { if (centres.length >= 5) break; if (centres.every((c) => Math.hypot(c[0] - pk2.p[0], c[1] - pk2.p[1], c[2] - pk2.p[2]) > 2.0)) centres.push(pk2.p); }
  // coarse search: every centre × rotation × torsion set
  const rng = mulberry32(job.seed || 7), rots = superFib(job.nRot || 220), nT = top.nTor;
  const torSets = [new Float64Array(nT)];
  for (let s = 0; s < (nT ? Math.min(14, 3 + 2 * nT) : 0); s++) { const t = new Float64Array(nT); for (let k = 0; k < nT; k++) t[k] = (rng() - 0.5) * 2 * Math.PI; torSets.push(t); }
  const cand = [];
  if (job.debugPose) { mapAt = eAt; job.debugObjective = objective(job.debugPose); mapAt = esAt; }
  for (const c of centres) for (const q of rots) for (const tor of torSets) { const pose = { q, t: c.slice(), tor }; cand.push({ pose, f: objective(pose) }); }
  cand.sort((a, b) => b.f - a.f);
  // keep the best candidates that differ from each other (atom r.m.s.d. above 1.5 Å), so several basins are refined
  const diverse = (list, nKeep, dmin) => {
    const out = [], xs = [];
    for (const c of list) {
      const xyz0 = poseCoords(base, top, c.pose, new Float64Array(3 * n));
      let ok = true;
      for (const o of xs) { let s2 = 0; for (let i = 0; i < 3 * n; i++) s2 += (xyz0[i] - o[i]) ** 2; if (Math.sqrt(s2 / n) < dmin) { ok = false; break; } }
      if (ok) { out.push(c); xs.push(xyz0); if (out.length >= nKeep) break; }
    }
    return out;
  };
  const keep = diverse(cand.slice(0, 600), 60, 1.5);
  // local refinement: random perturbations with shrinking amplitude, greedy acceptance; a torsion is re-drawn at random now and then
  const perturb = (pose, at, ar, atr) => {
    const p = { q: pose.q.slice(), t: pose.t.slice(), tor: Float64Array.from(pose.tor) };
    const which = rng(), all = which >= 0.85, doT = all || which < 0.33, doR = all || (which >= 0.33 && which < 0.66) || (!nT && which >= 0.66), doTor = nT && (all || (which >= 0.66 && which < 0.85));
    if (doT) for (let k = 0; k < 3; k++) p.t[k] += (rng() - 0.5) * 2 * at * (all ? 0.4 : 1);
    if (doR) { const ax = [rng() - 0.5, rng() - 0.5, rng() - 0.5], ang = (rng() - 0.5) * 2 * ar * (all ? 0.4 : 1); p.q = quatMul(quatAxis(ax, ang), p.q); const l = Math.hypot(p.q[0], p.q[1], p.q[2], p.q[3]); p.q = p.q.map((v) => v / l); }
    if (doTor) { const k = Math.floor(rng() * nT); p.tor[k] = rng() < 0.15 ? (rng() - 0.5) * 2 * Math.PI : p.tor[k] + (rng() - 0.5) * 2 * atr * (all ? 0.4 : 1); }
    return p;
  };
  const refine = (c, iters, at, ar, atr) => {
    let best = c.pose, fb = c.f;
    for (let it = 0; it < iters; it++) { const s = 0.08 + 0.92 * (1 - it / iters); const p = perturb(best, at * s, ar * s, atr * s), f = objective(p); if (f > fb) { fb = f; best = p; } }
    return { pose: best, f: fb };
  };
  const D2R = Math.PI / 180;
  let refined = keep.map((c) => refine(c, 70, 0.7, 25 * D2R, 60 * D2R));
  refined.sort((a, b) => b.f - a.f);
  refined = diverse(refined, 16, 1.0).map((c) => refine(c, 160, 0.5, 15 * D2R, 45 * D2R));
  refined.sort((a, b) => b.f - a.f);
  mapAt = eAt; refined.forEach((c) => { c.f = objective(c.pose); }); refined.sort((a, b) => b.f - a.f);
  refined = diverse(refined, 5, 1.0).map((c) => refine(c, 240, 0.3, 8 * D2R, 25 * D2R));
  refined.sort((a, b) => b.f - a.f);
  let best = refine(refined[0], 260, 0.2, 5 * D2R, 15 * D2R);
  // final pose and its scores
  const xyz = poseCoords(base, top, best.pose, new Float64Array(3 * n));
  const level = job.level != null ? job.level : 1.0;
  let inD = 0, zs = 0, zmin = Infinity, es = 0;
  for (let i = 0; i < n; i++) { const e = eAt(xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]), z = zAt(xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]); if (e >= level) inD++; zs += z; es += e; zmin = Math.min(zmin, z); }
  // RSCC: Gaussian-atom density on the box points within 2.5 Å of an atom against the event map
  const w = 0.5 + 0.22 * Math.max(0, (job.res || 1.5) - 1), w2 = 2 * w * w, R = 2.5, rg = Math.ceil(R / box.h), rc = new Float32Array(tot), mark = new Uint8Array(tot);
  for (let i = 0; i < n; i++) {
    const zi = ATOMIC_Z[lig.atoms[i].el] || 6, gi = Math.round((xyz[3 * i] - box.origin[0]) / box.h), gj = Math.round((xyz[3 * i + 1] - box.origin[1]) / box.h), gk = Math.round((xyz[3 * i + 2] - box.origin[2]) / box.h);
    for (let dk = -rg; dk <= rg; dk++) for (let dj = -rg; dj <= rg; dj++) for (let di = -rg; di <= rg; di++) {
      const a = gi + di, b = gj + dj, c = gk + dk; if (a < 0 || b < 0 || c < 0 || a >= box.n[0] || b >= box.n[1] || c >= box.n[2]) continue;
      const x = box.origin[0] + a * box.h - xyz[3 * i], y = box.origin[1] + b * box.h - xyz[3 * i + 1], z = box.origin[2] + c * box.h - xyz[3 * i + 2], d2 = x * x + y * y + z * z; if (d2 > R * R) continue;
      const q = a + box.n[0] * (b + box.n[1] * c); mark[q] = 1; rc[q] += zi * Math.exp(-d2 / w2);
    }
  }
  let sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0, m = 0;
  for (let q = 0; q < tot; q++) { if (!mark[q] || !box.inMask[q]) continue; const a = rc[q], b = E[q]; sa += a; sb += b; saa += a * a; sbb += b * b; sab += a * b; m++; }
  const va = saa - sa * sa / Math.max(1, m), vb = sbb - sb * sb / Math.max(1, m);
  const rscc = m > 10 && va > 0 && vb > 0 ? (sab - sa * sb / m) / Math.sqrt(va * vb) : 0;
  // clashes: model atoms closer than 2.2 Å to a ligand atom, and the closest contact
  let nClash = 0, minD = Infinity;
  for (let i = 0; i < n; i++) for (let q = 0; q < np; q++) { const d = Math.hypot(prot[3 * q] - xyz[3 * i], prot[3 * q + 1] - xyz[3 * i + 1], prot[3 * q + 2] - xyz[3 * i + 2]); if (d < minD) minD = d; if (d < 2.2) nClash++; }
  const fracIn = inD / n;
  const fit = Math.max(0, rscc) * fracIn * Math.max(0.5, 1 - 0.1 * nClash);
  return { code: lig.code, n, nTor: nT, xyz: Array.from(xyz, (v) => +v.toFixed(3)), rscc, fracIn, zMean: zs / n, zMin: zmin, eMean: es / n, nClash, minD: isFinite(minD) ? minD : null, fit, objective: best.f, bdc, level, nRot: rots.length, nCentres: centres.length, elapsed: (Date.now() - T0) / 1000 };
}
/* PDB lines of a fitted ligand (HETATM, chain L, residue 1) */
function ligandPdb(lig, fitRes, chain, occ, b) {
  const L = [];
  lig.atoms.forEach((a, i) => {
    const x = fitRes.xyz[3 * i], y = fitRes.xyz[3 * i + 1], z = fitRes.xyz[3 * i + 2];
    const nm = a.name.length === 4 ? a.name : (' ' + a.name).padEnd(4);
    L.push('HETATM' + String(9000 + i + 1).padStart(5) + ' ' + nm + ' ' + (fitRes.code || lig.code || 'LIG').padStart(3) + ' ' + (chain || 'L') + '   1    ' + x.toFixed(3).padStart(8) + y.toFixed(3).padStart(8) + z.toFixed(3).padStart(8) + (occ != null ? occ : 1).toFixed(2).padStart(6) + (b != null ? b : 30).toFixed(2).padStart(6) + '          ' + a.el.padStart(2));
  });
  return L.join('\n') + '\n';
}

Object.assign(EV, { LIG_VERSION, parseLigand, parseMolBlock, parseChemCompCif, parseLigandPdb, ligandTopology: topology, fitLigand, ligandPdb, poseCoords });
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

;
/* Sextant Events — the analysis of a whole campaign. runner.sample(job) and runner.zmaps(job) do the heavy work
 * (Web Workers / GPU on the page; direct calls in Node). ui: {log(m), stage(s, f), dataset(name, patch), zmap?(name, z, mu, x, grid)}.
 * Memory: the comparator pool of a shell stays resident; the test data sets are sampled in batches and freed. */
(function (root) {
'use strict';
const EV = root.EV;
const WATERS_ = new Set(['HOH', 'WAT', 'H2O', 'DOD']);

const DEFAULTS = {
  maxRfree: 0.40, maxRes: 3.5, cellTol: 0.04, maxRmsd: 1.5, spacing: 0.6, maskRadius: 6, shellStep: 0.25,
  poolMax: 60, K: 25, minGround: 10, apoOnly: false, apoPattern: 'apo', apoList: null, batch: 24, trim: 0,
  zcut: 2.5, zpeak: 3.0, vmin: 8, mergeDist: 3, offProtein: false, boxRadius: 8, bdcRegion: 2.5, maxEvents: 20, preset: 'standard',
  fitLigands: true, fitTop: 6, fitRot: 220, fitLevel: 1.0,
};
const PRESETS = {
  standard: { zcut: 2.5, zpeak: 3.0, vmin: 8 },        // close to PanDDA defaults
  weak: { zcut: 2.3, zpeak: 3.0, vmin: 5, offProtein: true },       // weak binders: smaller events kept, events on the model itself (side-chain moves) left out
  veryweak: { zcut: 2.0, zpeak: 3.0, vmin: 4, offProtein: true },   // very weak binders (1 − BDC < 0.1): PanDDA's minimum peak, a lower contour; more events to review
};

function median(a) { const s = a.slice().sort((x, y) => x - y); return s.length ? s[Math.floor(s.length / 2)] : null; }

async function analyse(ds, optsIn, runner, ui) {
  const o = Object.assign({}, DEFAULTS, PRESETS[optsIn && optsIn.preset] || {}, optsIn || {});
  const log = (m) => ui.log && ui.log(m), stage = (s, f) => ui.stage && ui.stage(s, f), mark = (name, patch) => ui.dataset && ui.dataset(name, patch);
  const T0 = Date.now();
  const apoSet = o.apoList && o.apoList.length ? new Set(o.apoList.map((s) => String(s).trim()).filter(Boolean)) : null;
  log(`Sextant Events ${EV.VERSION} · ${ds.length} data sets · Z cut-off ${o.zcut}, peak ≥ ${o.zpeak}, volume ≥ ${o.vmin} Å³ · ground state: ${o.apoOnly ? (apoSet ? apoSet.size + ' listed apo data sets' : 'data sets named “' + o.apoPattern + '”') : 'K nearest in map space'} (K = ${o.K}${o.trim ? ', robust fit at ' + o.trim + ' σ' : ''}).`);
  // ---- 1  filters
  const spgs = new Map(); ds.forEach((d) => d.header && d.header.spg && spgs.set(d.header.spg, (spgs.get(d.header.spg) || 0) + 1));
  const mainSpg = [...spgs.entries()].sort((a, b) => b[1] - a[1])[0];
  const cells = ds.filter((d) => d.header && d.header.spg === (mainSpg && mainSpg[0]) && d.header.cell).map((d) => d.header.cell);
  const mcell = [0, 1, 2].map((k) => median(cells.map((c) => c[k])));
  const use = [];
  for (const d of ds) {
    const h = d.header || {};
    let why = null;
    if (!h.dmin) why = 'no resolution in the PDB header';
    else if (mainSpg && h.spg !== mainSpg[0]) why = `space group ${h.spg} (the campaign is ${mainSpg[0]})`;
    else if (h.rfree != null && h.rfree > o.maxRfree) why = `R-free ${(100 * h.rfree).toFixed(1)}% > ${(100 * o.maxRfree).toFixed(0)}%`;
    else if (h.dmin > o.maxRes) why = `resolution ${h.dmin.toFixed(2)} Å worse than ${o.maxRes} Å`;
    else if (h.cell && mcell[0] && [0, 1, 2].some((k) => Math.abs(h.cell[k] - mcell[k]) / mcell[k] > o.cellTol)) why = `cell differs by more than ${(100 * o.cellTol).toFixed(0)}% from the median`;
    if (why) { mark(d.name, { status: 'excluded', reason: why }); continue; }
    d.apo = apoSet ? apoSet.has(d.name) : new RegExp(o.apoPattern, 'i').test(d.name);
    use.push(d);
  }
  const nLig = use.filter((d) => d.ligand).length;
  log(`${use.length} data sets pass the filters; ${ds.length - use.length} excluded.${o.fitLigands ? ` Ligands to fit in ${nLig} of them (best ${o.fitTop} events each).` : ' Ligand fitting is off.'}`);
  if (use.length < o.minGround + 1) throw new Error(`Only ${use.length} usable data sets; at least ${o.minGround + 1} are needed.`);
  // ---- 2  reference: best resolution among data sets with R-free at or below the median (apo first when listed)
  const rmed = median(use.map((d) => d.header.rfree || 0.3));
  const refPool = use.filter((d) => (d.header.rfree || 0.3) <= rmed);
  const ref = (refPool.some((d) => d.apo) ? refPool.filter((d) => d.apo) : refPool).sort((a, b) => a.header.dmin - b.header.dmin)[0];
  log(`Reference: ${ref.name} (${ref.header.dmin.toFixed(2)} Å, R-free ${ref.header.rfree != null ? (100 * ref.header.rfree).toFixed(1) + '%' : '—'}).`);
  const grid = EV.buildGrid(ref.pdbText, o.spacing, o.maskRadius);
  log(`Grid: ${o.spacing} Å spacing, ${grid.P.toLocaleString('en-US')} points within ${o.maskRadius} Å of the reference protein (box ${grid.n.join('×')}).`);
  const refMtz = MR.parseMTZ(await ref.getMtz());
  const best = Math.min(...use.map((d) => d.header.dmin));
  const refS2max = 1 / (best * best), refShells = EV.shellMeans(refMtz, EV.mapColumns(refMtz), refS2max, 20);
  // ---- 3  alignment of every data set onto the reference (global + local)
  const refCA = grid.refCA;
  for (const d of use.slice()) {
    try {
      const atoms = EV.parseAtoms(d.pdbText), ca = EV.caList(atoms);
      const al = EV.alignToReference(refCA, ca, 8);
      if (al.rmsd > o.maxRmsd) { mark(d.name, { status: 'excluded', reason: `Cα r.m.s.d. to the reference ${al.rmsd.toFixed(2)} Å > ${o.maxRmsd} Å` }); use.splice(use.indexOf(d), 1); continue; }
      d.align = al;
      // the data set's own atoms in the reference frame (distance of events to the model)
      const inv = EV.invert(al.global);
      d.refAtoms = atoms.filter((a) => !WATERS_.has(a.resName)).map((a) => ({ p: EV.apply(inv, a.p), label: `${a.resName} ${a.chain}${a.resSeq}`, name: a.name }));
      mark(d.name, { rmsd: al.rmsd, T: al.global });
    } catch (e) { mark(d.name, { status: 'excluded', reason: 'alignment failed: ' + e.message }); use.splice(use.indexOf(d), 1); }
  }
  // ---- 4  resolution shells
  const step = o.shellStep, shells = [];
  const lim0 = Math.ceil(best / step - 1e-6) * step;
  for (let lim = lim0; lim <= Math.max(...use.map((d) => d.header.dmin)) + 1e-6 + step; lim = +(lim + step).toFixed(3)) {
    const tests = use.filter((d) => d.header.dmin <= lim + 1e-6 && d.header.dmin > lim - step + 1e-6);
    if (tests.length) shells.push({ lim, tests });
  }
  // a shell whose pool is too small for a ground state hands its data sets to the next (lower-resolution) shell
  for (let i = 0; i < shells.length - 1; i++) {
    const pool = use.filter((d) => d.header.dmin <= shells[i].lim + 1e-6).length;
    if (pool < o.minGround + 1) { shells[i + 1].tests = shells[i].tests.concat(shells[i + 1].tests); shells[i].tests = []; }
  }
  for (let i = shells.length - 1; i >= 0; i--) if (!shells[i].tests.length) shells.splice(i, 1);
  log(`${shells.length} resolution shell${shells.length > 1 ? 's' : ''}: ${shells.map((s) => `${s.lim.toFixed(2)} Å (${s.tests.length})`).join(', ')}.`);
  const results = { grid, ref: ref.name, shells: [], events: [], opts: o };
  let nDone = 0;
  const totalTests = use.length;
  const sampleOne = async (d, lim) => (await runner.sample({ kind: 'sample', name: d.name, mtzBuf: await d.getMtz(), dres: lim, refShells, refS2max, P: grid.P, pts: grid.pts, nearCA: grid.nearCA, local: d.align.local }));
  for (let si = 0; si < shells.length; si++) {
    const sh = shells[si], shellTag = `Shell ${si + 1}/${shells.length} (${sh.lim.toFixed(2)} Å)`;
    // comparator pool: data sets at this resolution or better (apo first, or only, when asked), lowest R-free first
    let cand = use.filter((d) => d.header.dmin <= sh.lim + 1e-6);
    if (o.apoOnly) { const apo = cand.filter((d) => d.apo); if (apo.length >= o.minGround) cand = apo; else log(`  shell ${sh.lim.toFixed(2)} Å: only ${apo.length} apo data sets; all data sets are used as ground state.`); }
    cand = cand.slice().sort((a, b) => (b.apo - a.apo) || ((a.header.rfree || 0.3) - (b.header.rfree || 0.3))).slice(0, o.poolMax);
    if (cand.length < o.minGround + 1) { sh.tests.forEach((d) => mark(d.name, { status: 'excluded', reason: `too few data sets at ${sh.lim.toFixed(2)} Å or better for a ground state` })); nDone += sh.tests.length; continue; }
    // ---- the pool maps stay resident for the whole shell
    const maps = new Map();
    let k = 0;
    stage(`${shellTag}: sampling the ${cand.length} ground-state maps`, nDone / totalTests);
    await Promise.all(cand.map(async (d) => { const r = await sampleOne(d, sh.lim); maps.set(d, r.map); k++; mark(d.name, { B: r.B }); stage(`${shellTag}: ${k}/${cand.length} ground-state maps sampled`, (nDone + 0.3 * sh.tests.length * k / cand.length) / totalTests); }));
    const muPool = new Float32Array(grid.P); for (const d of cand) { const m = maps.get(d); for (let p = 0; p < grid.P; p++) muPool[p] += m[p]; } for (let p = 0; p < grid.P; p++) muPool[p] /= cand.length;
    const sigOf = new Map(cand.map((d) => [d, EV.qqSigma(maps.get(d), muPool, 3)]));
    const K = Math.min(o.K, cand.length - 1);
    let backend = '';
    // ---- the test data sets, in batches
    const B = Math.max(1, o.batch | 0);
    for (let b0 = 0; b0 < sh.tests.length; b0 += B) {
      const batch = sh.tests.slice(b0, b0 + B);
      const fresh = batch.filter((d) => !maps.has(d));
      let kk = 0;
      stage(`${shellTag}: sampling ${fresh.length} maps (${b0 + 1}–${b0 + batch.length} of ${sh.tests.length})`, (nDone + 0.3 * sh.tests.length + 0.7 * b0) / totalTests);
      await Promise.all(fresh.map(async (d) => { const r = await sampleOne(d, sh.lim); maps.set(d, r.map); kk++; mark(d.name, { B: r.B }); stage(`${shellTag}: ${kk}/${fresh.length} maps sampled (${b0 + 1}–${b0 + batch.length} of ${sh.tests.length})`, (nDone + 0.3 * sh.tests.length + 0.7 * (b0 + 0.6 * batch.length * kk / Math.max(1, fresh.length))) / totalTests); }));
      for (const d of batch) if (!sigOf.has(d)) sigOf.set(d, EV.qqSigma(maps.get(d), muPool, 3));
      // maps handed to the kernel: the pool, then the batch tests not in the pool
      const order = cand.concat(batch.filter((d) => !cand.includes(d)));
      const arr = order.map((d) => maps.get(d)), idx = new Map(order.map((d, i) => [d, i]));
      const poolIdx = cand.map((d) => idx.get(d)), sig = order.map((d) => sigOf.get(d));
      const tests = batch.map((d) => idx.get(d)), comps = [];
      for (const t of tests) {
        const cc = poolIdx.filter((i) => i !== t).map((i) => ({ i, c: EV.correlation(arr[t], arr[i], 5) })).sort((a, b) => b.c - a.c).slice(0, K);
        comps.push(...cc.map((x) => x.i));
        mark(order[t].name, { sigma: sig[t], ccMean: cc.reduce((s, x) => s + x.c, 0) / cc.length, shell: sh.lim, nComp: cc.length, comps: cc.map((x) => order[x.i].name) });
      }
      stage(`${shellTag}: Z-maps of data sets ${b0 + 1}–${b0 + batch.length} of ${sh.tests.length}`, (nDone + 0.3 * sh.tests.length + 0.7 * (b0 + 0.6 * batch.length)) / totalTests);
      const zr = await runner.zmaps({ kind: 'zmaps', maps: arr, nPts: grid.P, tests, comps, K, sig, trim: o.trim });
      backend = zr.backend;
      // events, BDC and boxes
      const fitJobs = [];
      tests.forEach((t, j) => {
        const d = order[t], z = zr.Z[j], mu = zr.M[j], x = arr[t];
        let s = 0, s2 = 0, n3 = 0; for (let p = 0; p < grid.P; p++) { s += z[p]; s2 += z[p] * z[p]; if (z[p] > 3) n3++; }
        const zstats = { mean: s / grid.P, rms: Math.sqrt(s2 / grid.P - (s / grid.P) ** 2), frac3: n3 / grid.P };
        let evs = EV.findEvents(z, grid, o);
        const hash = atomHash(d.refAtoms);
        evs.forEach((e) => {
          let on = 0; for (const q of e.members) { if (nearestIn(hash, [grid.pts[3 * q], grid.pts[3 * q + 1], grid.pts[3 * q + 2]], 1.4)) on++; }
          e.onProtein = on / e.members.length;
          const nr = nearestIn(hash, e.centroid, 12, true); e.near = nr ? nr.label + ' ' + nr.name : null; e.nearDist = nr ? nr.d : null;
        });
        if (o.offProtein) evs = evs.filter((e) => e.onProtein < 0.5);
        // data-set noise: fraction of the volume above Z 3 (≈0.13 % for pure noise); noisy maps make many spurious events
        const noise = Math.min(1, Math.sqrt(0.0025 / Math.max(zstats.frac3, 0.0025)));
        evs.sort((a, b) => b.peak * Math.log2(1 + b.vol / 4) - a.peak * Math.log2(1 + a.vol / 4));
        const list = evs.slice(0, o.maxEvents).map((e, k2) => {
          const region = EV.regionAround(e.members, grid, o.bdcRegion);
          const bd = EV.estimateBDC(x, mu, region, 7);
          const box = EV.boxAround(grid, e.centroid, o.boxRadius, [x, mu, z]);
          const score = e.peak * Math.log2(1 + e.vol / 4) * noise;
          return { idx: k2 + 1, dtag: d.name, score, noise, onProtein: e.onProtein, near: e.near, nearDist: e.nearDist, peak: e.peak, zmean: e.zmean, vol: e.vol, zint: e.zint, nBlobs: e.nBlobs, centroid: e.centroid, peakPos: e.peakPos, bdc: bd.bdc, ccLocal: bd.local, ccGlobal: bd.global, bdcCurve: bd.curve, box };
        });
        // site mode (--site x,y,z): one extra "event" at a chosen site in every data set (e.g. the active site), with its
        // event map, Z statistics and BDC, so that the ligand is fitted there even when no Z-map event is found
        if (o.siteCentre) {
          const c = o.siteCentre, R2 = (o.siteRadius || 3) ** 2, mem = []; let zmax = -1e9, zsum = 0, pk = c;
          for (let q = 0; q < grid.P; q++) { const dx = grid.pts[3 * q] - c[0], dy = grid.pts[3 * q + 1] - c[1], dz = grid.pts[3 * q + 2] - c[2]; if (dx * dx + dy * dy + dz * dz < R2) { mem.push(q); zsum += z[q]; if (z[q] > zmax) { zmax = z[q]; pk = [grid.pts[3 * q], grid.pts[3 * q + 1], grid.pts[3 * q + 2]]; } } }
          if (mem.length) {
            const region = EV.regionAround(mem, grid, o.bdcRegion), bd = EV.estimateBDC(x, mu, region, 7);
            const box = EV.boxAround(grid, c, o.boxRadius, [x, mu, z]);
            list.push({ idx: list.length + 1, dtag: d.name, score: 0, noise, onProtein: 0, near: o.siteName || 'site', nearDist: 0, peak: zmax, zmean: zsum / mem.length, vol: 0, zint: 0, nBlobs: 0, centroid: c, peakPos: pk, bdc: bd.bdc, ccLocal: bd.local, ccGlobal: bd.global, bdcCurve: bd.curve, box, site: true });
          }
        }
        if (ui.zmap) ui.zmap(d.name, z, mu, x, grid);
        if (o.fitLigands && d.ligand && runner.fit && list.length) {
          // the ligand is fitted into the best events of the data set (fitTop), each in a worker
          const protNear = d.refAtoms; // model atoms (no waters) in the reference frame; narrowed to the event box below
          for (const e of list.filter((e, i) => i < o.fitTop || e.site)) {
            const near = []; const R = o.boxRadius + 3.5;
            for (const a of protNear) { if (Math.abs(a.p[0] - e.centroid[0]) < R && Math.abs(a.p[1] - e.centroid[1]) < R && Math.abs(a.p[2] - e.centroid[2]) < R) near.push(a.p[0], a.p[1], a.p[2]); }
            fitJobs.push({ d, e, job: { kind: 'fit', box: e.box, bdc: e.bdc, lig: d.ligand, prot: new Float32Array(near), centroid: e.centroid, peakPos: e.peakPos, res: sh.lim, level: o.fitLevel, nRot: o.fitRot, seed: 7 + e.idx } });
          }
          mark(d.name, { status: 'fitting', zstats, events: list });
        } else mark(d.name, { status: 'done', zstats, events: list });
        results.events.push(...list);
      });
      if (fitJobs.length) {
        let kf = 0;
        stage(`${shellTag}: fitting the ligand into ${fitJobs.length} events (data sets ${b0 + 1}–${b0 + batch.length})`, (nDone + 0.3 * sh.tests.length + 0.7 * (b0 + 0.85 * batch.length)) / totalTests);
        await Promise.all(fitJobs.map(async (fj) => {
          try { fj.e.lig = await runner.fit(fj.job); } catch (err) { fj.e.ligError = err.message; log(`  ${fj.d.name} event ${fj.e.idx}: ligand fit failed (${err.message})`); }
          kf++; stage(`${shellTag}: ${kf}/${fitJobs.length} ligand fits (data sets ${b0 + 1}–${b0 + batch.length})`, (nDone + 0.3 * sh.tests.length + 0.7 * (b0 + (0.85 + 0.15 * kf / fitJobs.length) * batch.length)) / totalTests);
        }));
        const byDs = new Set(fitJobs.map((fj) => fj.d));
        for (const d of byDs) mark(d.name, { status: 'done', ligUpdate: fitJobs.filter((fj) => fj.d === d).map((fj) => ({ idx: fj.e.idx, lig: fj.e.lig || null, ligError: fj.e.ligError || null })) });
      }
      // free the maps of this batch (pool maps stay)
      for (const d of batch) if (!cand.includes(d)) maps.delete(d);
      nDone += batch.length;
    }
    log(`  shell ${sh.lim.toFixed(2)} Å: ${sh.tests.length} test, ${cand.length} in the pool, K = ${K}; Z-maps on ${backend}.`);
    results.shells.push({ lim: sh.lim, nTest: sh.tests.length, nPool: cand.length, K, backend });
    maps.clear();
  }
  // ---- 5  sites: events assigned to the nearest site centre within 6 Å (best events first; centres are running means)
  const evs = results.events.slice().sort((a, b) => b.score - a.score), sites = [];
  for (const e of evs) {
    let bestS = null, bd = 6;
    for (const st of sites) { const dd = Math.hypot(st.c[0] - e.centroid[0], st.c[1] - e.centroid[1], st.c[2] - e.centroid[2]); if (dd < bd) { bd = dd; bestS = st; } }
    if (!bestS) { bestS = { c: e.centroid.slice(), m: [] }; sites.push(bestS); }
    bestS.m.push(e); const n = bestS.m.length; for (let q = 0; q < 3; q++) bestS.c[q] += (e.centroid[q] - bestS.c[q]) / n;
  }
  const apoNames = new Set(use.filter((d) => d.apo).map((d) => d.name));
  sites.forEach((st) => { st.nd = new Set(st.m.map((e) => e.dtag)).size; st.na = new Set(st.m.map((e) => e.dtag).filter((n) => apoNames.has(n))).size; });
  sites.sort((a, b) => b.nd - a.nd || b.m.length - a.m.length);
  sites.forEach((st, k) => st.m.forEach((e) => { e.site = k + 1; }));
  results.sites = sites.map((st, k) => ({ id: k + 1, nDatasets: st.nd, nApo: st.na, fracDatasets: st.nd / Math.max(1, use.length), nEvents: st.m.length, centre: st.c, near: st.m[0].near }));
  results.elapsed = (Date.now() - T0) / 1000;
  log(`Done: ${evs.length} event${evs.length === 1 ? '' : 's'} in ${new Set(evs.map((e) => e.dtag)).size} data set${evs.length === 1 ? '' : 's'}, ${results.sites.length} site${results.sites.length === 1 ? '' : 's'}; ${results.elapsed.toFixed(0)} s.`);
  return results;
}

function atomHash(atoms) { const G = 4, m = new Map(); for (const a of atoms) { const k = Math.floor(a.p[0] / G) + ',' + Math.floor(a.p[1] / G) + ',' + Math.floor(a.p[2] / G); if (!m.has(k)) m.set(k, []); m.get(k).push(a); } return { m, G }; }
function nearestIn(h, c, r, ret) {
  const R = Math.ceil(r / h.G), gx = Math.floor(c[0] / h.G), gy = Math.floor(c[1] / h.G), gz = Math.floor(c[2] / h.G); let best = null, bd = r * r;
  for (let a = -R; a <= R; a++) for (let b = -R; b <= R; b++) for (let cc = -R; cc <= R; cc++) { const L = h.m.get((gx + a) + ',' + (gy + b) + ',' + (gz + cc)); if (!L) continue; for (const at of L) { const d = (at.p[0] - c[0]) ** 2 + (at.p[1] - c[1]) ** 2 + (at.p[2] - c[2]) ** 2; if (d <= bd) { if (!ret) return true; bd = d; best = at; } } }
  return ret ? (best ? Object.assign({ d: Math.sqrt(bd) }, best) : null) : false;
}
/* the data set's model moved into the reference frame (global transform), for the viewer and the export */
function alignedPdb(pdbText, align) {
  const inv = EV.invert(align.global);
  return pdbText.split('\n').filter((l) => !/^(CRYST1|SCALE|ANISOU)/.test(l)).map((l) => {
    if (!(l.startsWith('ATOM  ') || l.startsWith('HETATM'))) return l;
    const p = EV.apply(inv, [+l.slice(30, 38), +l.slice(38, 46), +l.slice(46, 54)]);
    return l.slice(0, 30) + p[0].toFixed(3).padStart(8) + p[1].toFixed(3).padStart(8) + p[2].toFixed(3).padStart(8) + l.slice(54);
  }).join('\n');
}
/* nearest residue of a model to a point: label and distance */
function nearestResidue(atoms, c) {
  let best = null, bd = Infinity;
  for (const a of atoms) { if (WATERS_.has(a.resName)) continue; const d = Math.hypot(a.p[0] - c[0], a.p[1] - c[1], a.p[2] - c[2]); if (d < bd) { bd = d; best = a; } }
  return best ? { label: `${best.resName} ${best.chain}${best.resSeq}`, atom: best.name, dist: bd } : null;
}

Object.assign(EV, { analyse, alignedPdb, nearestResidue, DEFAULTS, PRESETS });
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));

;

/* Sextant figure export: density panels on the ligand plane, as vector PDF and SVG. Echo Life Sciences.
   Shared by Sextant Events and Sextant Batch. Pure functions: no DOM, no libraries. */
(function (root) {
'use strict';
const SXFIG = {};
SXFIG.VERSION = '1.0';
const HALF = 7.0, STEP = 0.2, SLAB = 1.0;
const C = { map: '#2f6db5', f1: '#d7e5f6', f2: '#a9c7ec', prot: '#8a939e', lig: '#ffd400', ligEdge: '#6b5200', ink: '#1d2430', mut: '#6b737d', frame: '#c9cfd6', lab: '#5b636d' };

// ---- small linear algebra
function eig3(A) { // symmetric 3x3, Jacobi; returns eigenvectors as rows, largest eigenvalue first
  const a = A.map((r) => r.slice()), v = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
  for (let sweep = 0; sweep < 40; sweep++) {
    let off = 0; for (let i = 0; i < 3; i++) for (let j = i + 1; j < 3; j++) off += a[i][j] * a[i][j];
    if (off < 1e-18) break;
    for (let p = 0; p < 3; p++) for (let q = p + 1; q < 3; q++) {
      if (Math.abs(a[p][q]) < 1e-15) continue;
      const th = (a[q][q] - a[p][p]) / (2 * a[p][q]), t = Math.sign(th || 1) / (Math.abs(th) + Math.sqrt(th * th + 1)), c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < 3; k++) { const akp = a[k][p], akq = a[k][q]; a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq; }
      for (let k = 0; k < 3; k++) { const apk = a[p][k], aqk = a[q][k]; a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk; }
      for (let k = 0; k < 3; k++) { const vkp = v[k][p], vkq = v[k][q]; v[k][p] = c * vkp - s * vkq; v[k][q] = s * vkp + c * vkq; }
    }
  }
  const idx = [0, 1, 2].sort((i, j) => a[j][j] - a[i][i]);
  return idx.map((i) => [v[0][i], v[1][i], v[2][i]]);
}
const cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
/* best plane through a set of points (optionally weighted): centre, two in-plane axes, normal */
function plane(P, W) {
  let sw = 0; const c = [0, 0, 0];
  P.forEach((p, i) => { const w = W ? W[i] : 1; sw += w; for (let d = 0; d < 3; d++) c[d] += w * p[d]; });
  for (let d = 0; d < 3; d++) c[d] /= sw || 1;
  const A = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  P.forEach((p, i) => { const w = W ? W[i] : 1, q = [p[0] - c[0], p[1] - c[1], p[2] - c[2]]; for (let a = 0; a < 3; a++) for (let b = 0; b < 3; b++) A[a][b] += w * q[a] * q[b]; });
  let e = P.length >= 3 ? eig3(A) : [[1, 0, 0], [0, 1, 0], [0, 0, 1]];
  const e1 = e[0], e2 = e[1], n = cross(e1, e2);
  return { c, e1, e2, n };
}
SXFIG.plane = plane;

/* trilinear sampler of a Sextant box (orthogonal grid: origin, n, h, Float32 data in x-fastest... index = (z*ny + y)*nx + x is NOT assumed:
   the caller passes index(ix,iy,iz)). Outside the box: 0. */
SXFIG.boxSampler = function (box, data, scale) {
  const [nx, ny, nz] = box.n, h = box.h, o = box.origin, order = box.order || 'zyx';
  const at = order === 'xyz' ? (x, y, z) => data[(x * ny + y) * nz + z] : (x, y, z) => data[(z * ny + y) * nx + x];
  const s = scale || 1;
  return (p) => {
    const gx = (p[0] - o[0]) / h, gy = (p[1] - o[1]) / h, gz = (p[2] - o[2]) / h;
    const x0 = Math.floor(gx), y0 = Math.floor(gy), z0 = Math.floor(gz);
    if (x0 < 0 || y0 < 0 || z0 < 0 || x0 >= nx - 1 || y0 >= ny - 1 || z0 >= nz - 1) return 0;
    const fx = gx - x0, fy = gy - y0, fz = gz - z0;
    const c00 = at(x0, y0, z0) * (1 - fx) + at(x0 + 1, y0, z0) * fx, c10 = at(x0, y0 + 1, z0) * (1 - fx) + at(x0 + 1, y0 + 1, z0) * fx;
    const c01 = at(x0, y0, z0 + 1) * (1 - fx) + at(x0 + 1, y0, z0 + 1) * fx, c11 = at(x0, y0 + 1, z0 + 1) * (1 - fx) + at(x0 + 1, y0 + 1, z0 + 1) * fx;
    return ((c00 * (1 - fy) + c10 * fy) * (1 - fz) + (c01 * (1 - fy) + c11 * fy) * fz) * s;
  };
};

/* the map on the plane: maximum over a slab of +-SLAB along the normal */
function slabImage(sample, pl) {
  const n = Math.round(2 * HALF / STEP) + 1, img = new Float32Array(n * n).fill(-9);
  for (let o = -SLAB; o <= SLAB + 1e-6; o += 0.25) for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
    const a = -HALF + i * STEP, b = -HALF + j * STEP;
    const v = sample([pl.c[0] + a * pl.e1[0] + b * pl.e2[0] + o * pl.n[0], pl.c[1] + a * pl.e1[1] + b * pl.e2[1] + o * pl.n[1], pl.c[2] + a * pl.e1[2] + b * pl.e2[2] + o * pl.n[2]]);
    if (v > img[j * n + i]) img[j * n + i] = v;
  }
  return { img, n };
}

/* closed contour loops of img >= level (marching squares on an image padded with a low border, so every loop closes).
   Returned in image units (0..n-1). */
function contourLoops(img, n, level) {
  const N = n + 2, V = new Float32Array(N * N).fill(-1e9);
  for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) V[(j + 1) * N + i + 1] = img[j * n + i];
  const val = (i, j) => V[j * N + i];
  const hId = (i, j) => (j * N + i) * 2, vId = (i, j) => (j * N + i) * 2 + 1; // h: (i,j)-(i+1,j); v: (i,j)-(i,j+1)
  const pt = new Map(), adj = new Map();
  const link = (a, b) => { (adj.get(a) || adj.set(a, []).get(a)).push(b); (adj.get(b) || adj.set(b, []).get(b)).push(a); };
  const lerp = (v0, v1) => { const d = v1 - v0; let t = Math.abs(d) < 1e-12 ? 0.5 : (level - v0) / d; return Math.min(1, Math.max(0, t)); };
  const ptH = (i, j) => { const id = hId(i, j); if (!pt.has(id)) { const a = val(i, j), b = val(i + 1, j), t = Math.abs(a) > 1e8 ? 1 : Math.abs(b) > 1e8 ? 0 : lerp(a, b); pt.set(id, [i + t - 1, j - 1]); } return id; };
  const ptV = (i, j) => { const id = vId(i, j); if (!pt.has(id)) { const a = val(i, j), b = val(i, j + 1), t = Math.abs(a) > 1e8 ? 1 : Math.abs(b) > 1e8 ? 0 : lerp(a, b); pt.set(id, [i - 1, j + t - 1]); } return id; };
  for (let j = 0; j < N - 1; j++) for (let i = 0; i < N - 1; i++) {
    const a = val(i, j) >= level, b = val(i + 1, j) >= level, c = val(i + 1, j + 1) >= level, d = val(i, j + 1) >= level;
    const k = (a ? 1 : 0) | (b ? 2 : 0) | (c ? 4 : 0) | (d ? 8 : 0);
    if (k === 0 || k === 15) continue;
    const B = () => ptH(i, j), R = () => ptV(i + 1, j), T = () => ptH(i, j + 1), L = () => ptV(i, j);
    switch (k) {
      case 1: case 14: link(L(), B()); break;
      case 2: case 13: link(B(), R()); break;
      case 4: case 11: link(R(), T()); break;
      case 8: case 7: link(T(), L()); break;
      case 3: case 12: link(L(), R()); break;
      case 6: case 9: link(B(), T()); break;
      case 5: case 10: {
        const m = (val(i, j) + val(i + 1, j) + val(i + 1, j + 1) + val(i, j + 1)) / 4 >= level;
        if ((k === 5) === m) { link(L(), T()); link(B(), R()); } else { link(L(), B()); link(R(), T()); }
        break;
      }
    }
  }
  const seen = new Set(), loops = [];
  for (const start of adj.keys()) {
    if (seen.has(start)) continue;
    const loop = []; let cur = start, prev = -1;
    for (let guard = 0; guard < 100000; guard++) {
      seen.add(cur); loop.push(pt.get(cur));
      const nb = adj.get(cur); let nx = -1;
      for (const q of nb) if (q !== prev && !(seen.has(q) && q !== start)) { nx = q; break; }
      if (nx < 0 || nx === start) break;
      prev = cur; cur = nx;
    }
    if (loop.length >= 3) loops.push(loop);
  }
  return loops;
}
SXFIG.contourLoops = contourLoops;

function bondsByDistance(P, cut) {
  const out = []; for (let i = 0; i < P.length; i++) for (let j = i + 1; j < P.length; j++) { const d = Math.hypot(P[i][0] - P[j][0], P[i][1] - P[j][1], P[i][2] - P[j][2]); if (d < cut && d > 0.4) out.push([i, j]); }
  return out;
}
const mix = (hex, t) => { const v = [1, 3, 5].map((k) => parseInt(hex.slice(k, k + 2), 16)); return '#' + v.map((x) => Math.round(x + (255 - x) * (1 - t)).toString(16).padStart(2, '0')).join(''); };
const resLabel = (a) => { const n = a.resName || ''; return (n.length === 3 ? n[0] + n.slice(1).toLowerCase() : n) + a.resSeq; };
// approximate Helvetica advance widths (em)
function textW(s, size, bold) {
  let w = 0; for (const ch of String(s)) w += /[0-9]/.test(ch) ? 0.556 : /[MW@m%]/.test(ch) ? 0.86 : /[A-Z]/.test(ch) ? 0.68 : /[iljtf.,:;|' ·!\-()]/.test(ch) ? 0.3 : 0.52;
  return w * size * (bold ? 1.06 : 1);
}
SXFIG.textW = textW;

/* one panel -> drawing operations in a local frame: x,y in points, origin top-left, size S (square) plus title above and nothing below */
function panelOps(item, S) {
  const ops = [], k = S / (2 * HALF), X = (a) => (a + HALF) * k, Y = (b) => (HALF - b) * k;
  // plane: the ligand's heavy atoms, else the density around the centre
  let pl;
  const L = item.ligand, heavy = L ? L.xyz.map((p, i) => i).filter((i) => (L.els[i] || 'C').toUpperCase() !== 'H') : [];
  if (L && heavy.length >= 3) pl = plane(heavy.map((i) => L.xyz[i]));
  else {
    const P = [], W = [], c = item.centre;
    for (let x = -4; x <= 4; x += 0.5) for (let y = -4; y <= 4; y += 0.5) for (let z = -4; z <= 4; z += 0.5) { if (x * x + y * y + z * z > 16) continue; const p = [c[0] + x, c[1] + y, c[2] + z], v = item.sample(p); if (v >= item.levels[0]) { P.push(p); W.push(v); } }
    pl = P.length >= 4 ? plane(P, W) : { c: c.slice(), e1: [1, 0, 0], e2: [0, 1, 0], n: [0, 0, 1] };
  }
  const { img, n } = slabImage(item.sample, pl);
  const toXY = (q) => [X(-HALF + q[0] * STEP), Y(-HALF + q[1] * STEP)];
  ops.push({ t: 'clip', x: 0, y: 0, w: S, h: S });
  const fills = [C.f1, C.f2], lws = [0.45, 0.8];
  item.levels.forEach((lv, li) => {
    const loops = contourLoops(img, n, lv).map((lp) => lp.map(toXY));
    if (!loops.length) return;
    ops.push({ t: 'path', loops, fill: fills[li] || C.f2, stroke: null });
  });
  item.levels.forEach((lv, li) => {
    const loops = contourLoops(img, n, lv).map((lp) => lp.map(toXY));
    if (loops.length) ops.push({ t: 'path', loops, fill: null, stroke: C.map, lw: lws[li] || 0.8 });
  });
  // protein near the plane
  const proj = (p) => { const d = [p[0] - pl.c[0], p[1] - pl.c[1], p[2] - pl.c[2]]; return [dot(d, pl.e1), dot(d, pl.e2), dot(d, pl.n)]; };
  const near = [];
  for (const a of item.atoms || []) { const q = proj(a.p); if (Math.abs(q[2]) > 3.0 || Math.hypot(q[0], q[1], q[2]) > 8.5) continue; near.push({ a, q }); }
  const bd = bondsByDistance(near.map((x) => x.a.p), 1.75);
  for (const [i, j] of bd) {
    const qi = near[i].q, qj = near[j].q, depth = Math.min(Math.abs(qi[2]), Math.abs(qj[2]));
    ops.push({ t: 'line', x1: X(qi[0]), y1: Y(qi[1]), x2: X(qj[0]), y2: Y(qj[1]), stroke: mix(C.prot, Math.max(0.25, 1 - depth / 3.2)), lw: 0.6 });
  }
  // ligand
  if (L && heavy.length) {
    const Q = L.xyz.map(proj), isH = (i) => (L.els[i] || 'C').toUpperCase() === 'H';
    const bonds = (L.bonds && L.bonds.length ? L.bonds : bondsByDistance(L.xyz, 1.9)).filter(([i, j]) => !isH(i) && !isH(j));
    for (const [i, j] of bonds) ops.push({ t: 'line', x1: X(Q[i][0]), y1: Y(Q[i][1]), x2: X(Q[j][0]), y2: Y(Q[j][1]), stroke: C.ligEdge, lw: 2.0, cap: 1 });
    for (const [i, j] of bonds) ops.push({ t: 'line', x1: X(Q[i][0]), y1: Y(Q[i][1]), x2: X(Q[j][0]), y2: Y(Q[j][1]), stroke: C.lig, lw: 1.1, cap: 1 });
  }
  // residue labels: the three residues closest to the centre
  const byRes = new Map();
  for (const x of near) { const key = x.a.chain + '|' + x.a.resSeq + '|' + x.a.resName; (byRes.get(key) || byRes.set(key, []).get(key)).push(x); }
  const labs = [...byRes.values()].map((A) => ({ d: Math.min(...A.map((x) => Math.hypot(x.q[0], x.q[1], x.q[2]))), t: resLabel(A[0].a), c: [A.reduce((s, x) => s + x.q[0], 0) / A.length, A.reduce((s, x) => s + x.q[1], 0) / A.length] })).sort((a, b) => a.d - b.d).slice(0, 5);
  const fs = Math.max(3.6, S * 0.036);
  const placed = [];
  for (const l of labs) {
    if (Math.abs(l.c[0]) > HALF - 0.9 || Math.abs(l.c[1]) > HALF - 0.9) continue;
    const w = textW(l.t, fs) + 2;
    if (placed.some((q) => Math.abs(q[0] - X(l.c[0])) < (q[2] + w) / 2 + 1 && Math.abs(q[1] - Y(l.c[1])) < fs * 1.4)) continue;
    placed.push([X(l.c[0]), Y(l.c[1]), w]);
    ops.push({ t: 'rect', x: X(l.c[0]) - w / 2, y: Y(l.c[1]) - fs * 0.62, w, h: fs * 1.24, fill: '#ffffff', r: 1 });
    ops.push({ t: 'text', x: X(l.c[0]), y: Y(l.c[1]) + fs * 0.35, s: l.t, size: fs, color: C.lab, anchor: 'middle' });
  }
  // footer inside the panel
  if (item.footer) {
    const f2 = Math.max(3.6, S * 0.037), w = textW(item.footer, f2) + 3;
    ops.push({ t: 'rect', x: 1.5, y: S - f2 * 1.5 - 1.5, w: Math.min(S - 3, w), h: f2 * 1.5, fill: '#ffffff', r: 1 });
    ops.push({ t: 'text', x: 3, y: S - f2 * 0.5 - 1.5, s: item.footer, size: f2, color: '#333333', anchor: 'start' });
  }
  ops.push({ t: 'unclip' });
  ops.push({ t: 'rect', x: 0, y: 0, w: S, h: S, fill: null, stroke: C.frame, lw: 0.5 });
  return ops;
}

/* lay the panels out on pages. opts: { title, subtitle, cols, rows, page:[W,H] } -> pages: [{W,H,ops}] */
SXFIG.layout = function (items, opts) {
  const o = Object.assign({ cols: 4, rows: 5, page: [595.28, 841.89], margin: 28, gap: 8, title: 'Sextant', subtitle: '' }, opts || {});
  const [W, H] = o.page, head = 34, titleH = 17;
  const S = Math.min((W - 2 * o.margin - (o.cols - 1) * o.gap) / o.cols, (H - 2 * o.margin - head - (o.rows - 1) * o.gap) / o.rows - titleH);
  const per = o.cols * o.rows, nPages = Math.max(1, Math.ceil(items.length / per)), pages = [];
  for (let pg = 0; pg < nPages; pg++) {
    const ops = [];
    ops.push({ t: 'text', x: o.margin, y: o.margin + 8, s: o.title, size: 9.5, bold: true, color: C.ink, anchor: 'start' });
    ops.push({ t: 'text', x: o.margin, y: o.margin + 19, s: o.subtitle, size: 6.2, color: C.mut, anchor: 'start' });
    ops.push({ t: 'text', x: W - o.margin, y: o.margin + 8, s: `page ${pg + 1} of ${nPages}`, size: 6.2, color: C.mut, anchor: 'end' });
    // legend
    const lx = W - o.margin - 150, ly = o.margin + 17;
    ops.push({ t: 'line', x1: lx, y1: ly, x2: lx + 12, y2: ly, stroke: C.ligEdge, lw: 2.2, cap: 1 }); ops.push({ t: 'line', x1: lx, y1: ly, x2: lx + 12, y2: ly, stroke: C.lig, lw: 1.3, cap: 1 });
    ops.push({ t: 'text', x: lx + 15, y: ly + 2.1, s: o.ligandLabel || 'fitted ligand', size: 6, color: C.ink, anchor: 'start' });
    ops.push({ t: 'line', x1: lx + 70, y1: ly, x2: lx + 82, y2: ly, stroke: C.prot, lw: 0.8 }); ops.push({ t: 'text', x: lx + 85, y: ly + 2.1, s: 'protein', size: 6, color: C.ink, anchor: 'start' });
    ops.push({ t: 'rect', x: lx + 116, y: ly - 3.2, w: 9, h: 6.4, fill: C.f2, stroke: C.map, lw: 0.6 }); ops.push({ t: 'text', x: lx + 128, y: ly + 2.1, s: 'map', size: 6, color: C.ink, anchor: 'start' });
    items.slice(pg * per, (pg + 1) * per).forEach((it, q) => {
      const cx = q % o.cols, cy = Math.floor(q / o.cols), x0 = o.margin + cx * (S + o.gap), y0 = o.margin + head + cy * (S + titleH + o.gap);
      const tmax = S; let t1 = it.title || '', t2 = it.sub || '';
      while (t1.length > 4 && textW(t1, 6.2, true) > tmax) t1 = t1.slice(0, -2); while (t2.length > 4 && textW(t2, 5.4) > tmax) t2 = t2.slice(0, -2);
      ops.push({ t: 'text', x: x0, y: y0 + 6.2, s: t1, size: 6.2, bold: true, color: C.ink, anchor: 'start' });
      ops.push({ t: 'text', x: x0, y: y0 + 13.2, s: t2, size: 5.4, color: C.mut, anchor: 'start' });
      ops.push({ t: 'push', x: x0, y: y0 + titleH });
      for (const op of panelOps(it, S)) ops.push(op);
      ops.push({ t: 'pop' });
    });
    pages.push({ W, H, ops });
  }
  return pages;
};

// ---- SVG
const escX = (s) => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
const f = (v) => (Math.round(v * 100) / 100).toString();
SXFIG.svg = function (page) {
  const out = [`<svg xmlns="http://www.w3.org/2000/svg" width="${f(page.W)}pt" height="${f(page.H)}pt" viewBox="0 0 ${f(page.W)} ${f(page.H)}" font-family="Helvetica, Arial, sans-serif">`, `<rect width="${f(page.W)}" height="${f(page.H)}" fill="#ffffff"/>`];
  let clipN = 0; const idp = 'c' + Math.random().toString(36).slice(2, 7);
  for (const op of page.ops) {
    if (op.t === 'push') out.push(`<g transform="translate(${f(op.x)},${f(op.y)})">`);
    else if (op.t === 'pop') out.push('</g>');
    else if (op.t === 'clip') { clipN++; out.push(`<clipPath id="${idp}${clipN}"><rect x="${f(op.x)}" y="${f(op.y)}" width="${f(op.w)}" height="${f(op.h)}"/></clipPath><g clip-path="url(#${idp}${clipN})">`); }
    else if (op.t === 'unclip') out.push('</g>');
    else if (op.t === 'path') out.push(`<path d="${op.loops.map((lp) => 'M' + lp.map((p) => f(p[0]) + ' ' + f(p[1])).join('L') + 'Z').join('')}" fill="${op.fill || 'none'}" fill-rule="evenodd" stroke="${op.stroke || 'none'}"${op.stroke ? ` stroke-width="${f(op.lw)}" stroke-linejoin="round"` : ''}/>`);
    else if (op.t === 'line') out.push(`<line x1="${f(op.x1)}" y1="${f(op.y1)}" x2="${f(op.x2)}" y2="${f(op.y2)}" stroke="${op.stroke}" stroke-width="${f(op.lw)}"${op.cap ? ' stroke-linecap="round"' : ''}/>`);
    else if (op.t === 'rect') out.push(`<rect x="${f(op.x)}" y="${f(op.y)}" width="${f(op.w)}" height="${f(op.h)}"${op.r ? ` rx="${f(op.r)}"` : ''} fill="${op.fill || 'none'}"${op.fill === '#ffffff' && !op.stroke ? ' fill-opacity="0.8"' : ''}${op.stroke ? ` stroke="${op.stroke}" stroke-width="${f(op.lw)}"` : ''}/>`);
    else if (op.t === 'text') out.push(`<text x="${f(op.x)}" y="${f(op.y)}" font-size="${f(op.size)}"${op.bold ? ' font-weight="bold"' : ''} fill="${op.color}"${op.anchor !== 'start' ? ` text-anchor="${op.anchor}"` : ''}>${escX(op.s)}</text>`);
  }
  out.push('</svg>');
  return out.join('\n');
};

// ---- PDF (vector, Helvetica; one content stream per page)
const rgb = (hex) => [1, 3, 5].map((k) => (parseInt(hex.slice(k, k + 2), 16) / 255).toFixed(3)).join(' ');
function pdfText(s) { // WinAnsi with the few symbols the figure uses
  let o = '';
  for (const ch of String(s)) {
    const c = ch.codePointAt(0);
    if (ch === '(' || ch === ')' || ch === '\\') o += '\\' + ch;
    else if (c >= 32 && c < 127) o += ch;
    else if (ch === '−' || ch === '–' || ch === '—') o += '-';
    else if (ch === 'σ') o += 'sigma';
    else if (ch === 'Å') o += '\\305';
    else if (ch === '·') o += '\\267';
    else if (ch === '±') o += '\\261';
    else if (ch === '²') o += '\\262';
    else if (ch === '³') o += '\\263';
    else if (ch === 'α') o += 'alpha'; else if (ch === 'β') o += 'beta';
    else if (c >= 160 && c <= 255) o += '\\' + c.toString(8).padStart(3, '0');
    else o += '?';
  }
  return o;
}
SXFIG.pdf = function (pages, meta) {
  const enc = (s) => { const u = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i) & 255; return u; };
  const objs = []; // strings (latin-1)
  const add = (s) => { objs.push(s); return objs.length; };
  const fontR = add('<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>');
  const fontB = add('<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>');
  const pagesId = objs.length + 1; objs.push(null);
  const kids = [];
  for (const pg of pages) {
    const H = pg.H, c = [], stack = [[0, 0]]; let ox = 0, oy = 0;
    const PX = (x) => f(x + ox), PY = (y) => f(H - (y + oy));
    for (const op of pg.ops) {
      if (op.t === 'push') { stack.push([ox, oy]); ox += op.x; oy += op.y; }
      else if (op.t === 'pop') { [ox, oy] = stack.pop(); }
      else if (op.t === 'clip') c.push(`q ${PX(op.x)} ${PY(op.y + op.h)} ${f(op.w)} ${f(op.h)} re W n`);
      else if (op.t === 'unclip') c.push('Q');
      else if (op.t === 'path') {
        const d = op.loops.map((lp) => lp.map((p, i) => `${PX(p[0])} ${PY(p[1])} ${i ? 'l' : 'm'}`).join(' ') + ' h').join(' ');
        if (op.fill) c.push(`${rgb(op.fill)} rg ${d} f*`);
        if (op.stroke) c.push(`${rgb(op.stroke)} RG ${f(op.lw)} w 1 j ${d} S`);
      }
      else if (op.t === 'line') c.push(`${rgb(op.stroke)} RG ${f(op.lw)} w ${op.cap ? 1 : 0} J ${PX(op.x1)} ${PY(op.y1)} m ${PX(op.x2)} ${PY(op.y2)} l S`);
      else if (op.t === 'rect') {
        const r = `${PX(op.x)} ${PY(op.y + op.h)} ${f(op.w)} ${f(op.h)} re`;
        if (op.fill) c.push(`${rgb(op.fill)} rg ${r} f`);
        if (op.stroke) c.push(`${rgb(op.stroke)} RG ${f(op.lw)} w ${r} S`);
      }
      else if (op.t === 'text') {
        const w = textW(op.s, op.size, op.bold), x = op.anchor === 'middle' ? op.x - w / 2 : op.anchor === 'end' ? op.x - w : op.x;
        c.push(`BT /${op.bold ? 'F2' : 'F1'} ${f(op.size)} Tf ${rgb(op.color)} rg ${PX(x)} ${PY(op.y)} Td (${pdfText(op.s)}) Tj ET`);
      }
    }
    const stream = c.join('\n');
    const cid = add(`<< /Length ${stream.length} >>\nstream\n${stream}\nendstream`);
    kids.push(add(`<< /Type /Page /Parent ${pagesId} 0 R /MediaBox [0 0 ${f(pg.W)} ${f(pg.H)}] /Resources << /Font << /F1 ${fontR} 0 R /F2 ${fontB} 0 R >> >> /Contents ${cid} 0 R >>`));
  }
  objs[pagesId - 1] = `<< /Type /Pages /Kids [${kids.map((k) => k + ' 0 R').join(' ')}] /Count ${kids.length} >>`;
  const cat = add(`<< /Type /Catalog /Pages ${pagesId} 0 R >>`);
  const info = add(`<< /Title (${pdfText((meta && meta.title) || 'Sextant figure')}) /Producer (${pdfText((meta && meta.producer) || 'Sextant')}) >>`);
  let body = '%PDF-1.4\n%\xE2\xE3\xCF\xD3\n'; const offs = [];
  objs.forEach((o, i) => { offs.push(body.length); body += `${i + 1} 0 obj\n${o}\nendobj\n`; });
  const xref = body.length;
  body += `xref\n0 ${objs.length + 1}\n0000000000 65535 f \n` + offs.map((o) => String(o).padStart(10, '0') + ' 00000 n \n').join('') + `trailer\n<< /Size ${objs.length + 1} /Root ${cat} 0 R /Info ${info} 0 R >>\nstartxref\n${xref}\n%%EOF\n`;
  return enc(body);
};

/* minimal ZIP (stored, no compression) for the SVG pages */
SXFIG.zip = function (files) {
  const te = new TextEncoder(), crcT = (() => { const t = new Uint32Array(256); for (let n = 0; n < 256; n++) { let c = n; for (let k = 0; k < 8; k++) c = c & 1 ? 0xEDB88320 ^ (c >>> 1) : c >>> 1; t[n] = c >>> 0; } return t; })();
  const crc = (u) => { let c = 0xFFFFFFFF; for (let i = 0; i < u.length; i++) c = crcT[(c ^ u[i]) & 255] ^ (c >>> 8); return (c ^ 0xFFFFFFFF) >>> 0; };
  const parts = [], cen = []; let off = 0;
  for (const fl of files) {
    const name = te.encode(fl.name), data = typeof fl.data === 'string' ? te.encode(fl.data) : fl.data, cr = crc(data);
    const lh = new DataView(new ArrayBuffer(30)); lh.setUint32(0, 0x04034b50, true); lh.setUint16(4, 20, true); lh.setUint16(6, 0x0800, true); lh.setUint32(14, cr, true); lh.setUint32(18, data.length, true); lh.setUint32(22, data.length, true); lh.setUint16(26, name.length, true);
    parts.push(new Uint8Array(lh.buffer), name, data);
    const ch = new DataView(new ArrayBuffer(46)); ch.setUint32(0, 0x02014b50, true); ch.setUint16(4, 20, true); ch.setUint16(6, 20, true); ch.setUint16(8, 0x0800, true); ch.setUint32(16, cr, true); ch.setUint32(20, data.length, true); ch.setUint32(24, data.length, true); ch.setUint16(28, name.length, true); ch.setUint32(42, off, true);
    cen.push(new Uint8Array(ch.buffer), name); off += 30 + name.length + data.length;
  }
  const cenLen = cen.reduce((s, u) => s + u.length, 0), end = new DataView(new ArrayBuffer(22));
  end.setUint32(0, 0x06054b50, true); end.setUint16(8, files.length, true); end.setUint16(10, files.length, true); end.setUint32(12, cenLen, true); end.setUint32(16, off, true);
  const all = parts.concat(cen, [new Uint8Array(end.buffer)]), out = new Uint8Array(all.reduce((s, u) => s + u.length, 0)); let p = 0; for (const u of all) { out.set(u, p); p += u.length; }
  return out;
};

if (typeof module !== 'undefined' && module.exports) module.exports = SXFIG;
root.SXFIG = SXFIG;
})(typeof self !== 'undefined' ? self : (typeof window !== 'undefined' ? window : globalThis));


;module.exports = { EV: globalThis.EV, MR: globalThis.MR, SXFIG: globalThis.SXFIG, SFCIF: globalThis.SFCIF };
