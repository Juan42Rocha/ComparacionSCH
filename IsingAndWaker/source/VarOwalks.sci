//
// Calcular varianza de los caminantes,
// esto solo datos generados por el caminante
// w1 sin ising
//

exec('../../QInfLib/LCFuct.sci',-2)
exec('../../QInfLib/Map3qb.sci',-2)

//Ns = [10,12,14,100];
//for k= 1:4;
N = 10;
folderW = "/../data/w1/"
folderI = "/../data/N"+string(N)+"/";

//Pv_w1C_N10_Mts1_0000011111
fI = string(N)+"_Mts60_0000011111.ou"


ps= fscanfMat(folderI+"Pv_w1S_N"+fI)
pc= fscanfMat(folderI+"Pv_w1C_N"+fI)
ph= fscanfMat(folderI+"Pv_w1H_N"+fI)


[x,m1,vars] = variancewalker(ps(2:N+1,:)) 
[x,m1,varc] = variancewalker(pc(2:N+1,:)) 
[x,m1,varh] = variancewalker(ph(2:N+1,:)) 
	    
//fig = file("open",folderW+"Is_SCHvar_N"+string(N)+".dat","unknown")
// write(fig,"# varS   varC   varS")
// write(fig, [vars'  varc' varh'],"(3f11.6)")
// file("close",fig)
//end

 //fig = mopen(folderW+"Is_SCHvar_N"+string(N)+".dat","wt")
 fprintfMat(folderW+"Is_SCHvar_N"+string(N)+".dat", [vars'  varc' varh'], "%.4e")
// mclose("all")