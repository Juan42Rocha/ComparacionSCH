


function ts =  halftime(N,mts);
ds = fscanfMat("..\Local2wdata\S\ProbEqN"+string(N)+"_Mts"+string(mts)+"N8.dat");
dc = fscanfMat("..\Local2wdata\C\ProbEqN"+string(N)+"_Mts"+string(mts)+"N8.dat");
dh = fscanfMat("..\Local2wdata\H\ProbEqN"+string(N)+"_Mts"+string(mts)+"N8.dat");

[t1,idxs] = unique(ds(:,2));
[t1,idxc] = unique(dc(:,2));
[t1,idxh] = unique(dh(:,2));

tms = interp1(ds(idxs,2),ds(idxs,1), 0.5, "linear")
tmc = interp1(dc(idxc,2),ds(idxc,1), 0.5, "linear")
tmh = interp1(dh(idxh,2),dh(idxh,1), 0.5, "linear")

ts = [ tms tmc tmh];

end

N = [10 12 14 16  18 20 22 24  26 30  40]
mts = [ 120 120 120 120 120 120 120 120 120 180 360   ]

data = zeros(11,4);

for k=1:11
  t =   halftime(N(k),mts(k));
  data(k,:) = [ N(k) t];
end


//HCS
//2.07  1.93  1.78
