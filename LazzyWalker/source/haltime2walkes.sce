


function ts =  halftime(N,mts);
ds = fscanfMat("..\2wdata\S\ProbEqN"+string(N)+"_Mts"+string(mts)+".dat");
dc = fscanfMat("..\2wdata\C\ProbEqN"+string(N)+"_Mts"+string(mts)+".dat");
dh = fscanfMat("..\2wdata\H\ProbEqN"+string(N)+"_Mts"+string(mts)+".dat");

[t1,idxs] = unique(ds(:,2));
[t1,idxc] = unique(dc(:,2));
[t1,idxh] = unique(dh(:,2));

tms = interp1(ds(idxs,2),ds(idxs,1), 0.5, "linear")
tmc = interp1(dc(idxc,2),ds(idxc,1), 0.5, "linear")
tmh = interp1(dh(idxh,2),dh(idxh,1), 0.5, "linear")

ts = [ tms tmc tmh];

end

N = [8 10 14 18 22 26 30  40]
mts = [ 120 120 120 120 120 120 180  360 ]

data = zeros(8,4);

for k=1:8
  t =   halftime(N(k),mts(k));
  data(k,:) = [ N(k) t];
end


//HCS
//2.07  1.93  1.78
