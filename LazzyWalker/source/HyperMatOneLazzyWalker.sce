

exec('../../QInfLib/LCFuct.sci',-1)
exec('../../QInfLib/WkFunct.sci',-1)


// ==========================
//   Definition of parameters
// ==========================
N     = 20;             // Numero de espacios 
//Ncase = 'H'            // "C" "H" "S"
//Mts   = 120 ;


Eh = 0;
Es = 0;
Ec = 0;

for j=N/2;
   h = Lkraus(j,1,"H",N);
   s = Lkraus(j,1,"S",N)
   Eh = Eh + kron(h,h);
   Es = Es + kron(s,s);
end

Eh = Eh/N;
Es = Es/N;

T = TmatLazzyW((N-1)/N,1/(2*N));

for j=1:N;
   for k=1:N;
      if T(j,k) ~=0 then
         Tjk = zeros(N,N);
	 Tjk(j,k) = T(j,k);
         Ec = Ec +  kron(sqrt(Tjk),sqrt(Tjk) );
      end
   end
end

Ec2 = TmatLazzyW((N-1)/N,1/(2*N));

[Hvec,Hval] = spec(Eh);
[Hval,idx] = gsort(diag(real(Hval)),"g","d");
Hvec  = Hvec(:,idx) 

[Svec,Sval] = spec(Es);
[Sval,idx] = gsort(diag(real(Sval)),"g","d");
Svec  = Svec(:,idx)

[Cvec,Cval] = spec(Ec);
[Cval,idx] = gsort(diag(real(Cval)),"g","d");
Cvec  = Cvec(:,idx)

// [Cvec2,Cval2] = spec(Ec2);
// [Cval2,idx2] = gsort(diag(Cval2),"g","d");
// Cvec2  = Cvec2(:,idx2)



Svec(abs(Svec) < 1e-10) = 0
Cvec(abs(Cvec) < 1e-10) = 0
Hvec(abs(Hvec) < 1e-10) = 0

Sval(abs(Sval) < 1e-10) = 0
Cval(abs(Cval) < 1e-10) = 0
Hval(abs(Hval) < 1e-10) = 0


[Cvec2,Cval2] = eigs(Ec);
[Cval2,idx2] = gsort(diag(Cval2),"g","d");
Cvec2  = Cvec2(:,idx2)