//===================================================
// Funciones para los camianates y los intentos
// de camianates cuánticos
//===================================================




//===================================================
// Camiante clasico un paso sobre el vector
// paso a la izquierda con prob l
// paso a la derecha con prob r
// no se mueve con prob 1-l-r
//===================================================
function [fp] = PasoCwalk(p,l,r)
   n = size(p,1);
   c = 1 - r -l;
   fp = zeros(n,1);
   for k = 2:n-1;
      fp(k) =  p(k-1)*l + p(k)*c + p(k+1)*r;  
   end
   fp(1) = p(1)*c+p(2)*l;
   fp(n) = p(n)*c+p(n-1)*r;
end

// //===================================================
// // calcula varianza del camiante prob es la matriz
// // formada por los vectores de probabilidad
// // donde donde cada columna es la prob para un tiemp
// //===================================================
// function [x,m1,var] = variancewalker(prob)
  
//     [nx,nt] = size(prob);
//     x(1:nx) = [-nx/2+1:nx/2];
//     m1 = x*prob;
//     m2 = x.^2*prob;
//     var = m2-m1.^2;
    
// end


//===================================================
// Genera las matrice L y R para el paso a la izquierda
// y la derecha de forma local
// n tamanio del espacio
// p posicion donde se quire hacer el paso
//====================================================
function [L,R] = Cwalkstep(n,p)
  
   block = ones(2,2)*0.5;

   L = eye(n,n);
   R = eye(n,n);
   L(p-1:p,p-1:p) = block;
   R(p:p+1,p:p+1) = block;

end

//===================================================
//====================================================
function [b,m] = Cwalkstep2(n,p)
     
   block = [0.5 0.5; 0.5  0.5];
   move = zeros(2,2);
   move(2,:) = 1;
   
  
   b = eye(n,n);
   m = eye(n,n);
   b(p-1:p,p-1:p) = block;
   m(p:p+1,p:p+1) = move;
   
end


//===================================================
// General operador de kraus? unitario para la versión
// de forma local
// n tamño del espacio
// p posición donde se queire hacer el paso
// Ncase operador a usar
//===================================================
function [L,R] = Qwalkstep(n,p,Ncase)

    if Ncase == "H" then;
        op = [1 1 ; 1 -1]./sqrt(2);
    elseif Ncase == "S"  then;
        op = [1 -1 ; 1 1]./sqrt(2);
    else
        disp("Error en Ncase")
        exit
    end
    L = eye(n,n);
    R = eye(n,n);
    L(p-1:p,p-1:p) = op;
    R(p:p+1,p:p+1) = op;

end


    // for k=1:t2;
    //     str = dec2bin(t(k)-1,Nqb);
    // 	wlpos = IsingToWalker(str);
    //     count(k,:) = [wlpos  p(t(k))];
    // end





//===================================================
// calcula varianza del camiante prob es la matriz
// formada por los vectores de probabilidad
// donde donde cada columna es la prob para un tiempo
//===================================================
function [x,m1,var] = variancewalker(prob)
  
    [nx,nt] = size(prob);
    x(1:nx) = [-nx/2+1:nx/2];
    t = sum(prob,1);
    for k=1:nt;
    	prob(:,k) = (1/t(k)).*prob(:,k);
    end
    m1 = x*prob;
    m2 = x.^2*prob;
    var = sqrt(m2-m1.^2);
    
end


//===================================================
// genera las matrice L y R para el paso a la izquierda
// y la derecha de forma local
// n tamanio del espacio
// p posicion donde se quire hacer el paso
//====================================================
function [L,R] = Cwalkstep(n,p)
  
   block = ones(2,2)*0.5;

   L = eye(n,n);
   R = eye(n,n);
   L(p-1:p,p-1:p) = block;
   R(p:p+1,p:p+1) = block;

end


//===================================================
//====================================================
function [k1p,k2p,k1i,k2i] = QwalkOp2(n,p)
     
   block = [1  1;
            0  0 ;
	    1  -1]./sqrt(2);
   
   aux = eye(n,n);
   proy = eye(n,n);
   aux1 = eye(n,n);
   proy1 = eye(n,n);
   for k = 1:2:n-1; 
       aux(k:k+2,k:k+1) = block;
   end
   for k = 1:4:n-1;
       proy(k:k+1,k:k+1) = zeros(2,2);
   end

   for k = 2:2:n-2; 
       aux1(k:k+2,k:k+1) = block;
   end
   for k = 2:4:n-2;
       proy1(k:k+1,k:k+1) = zeros(2,2);
   end
   
   k1p =  aux*proy;
   k2p =  aux*(eye(n,n)-proy)
   k1i =  aux1*proy1;
   k2i =  aux1*(eye(n,n)-proy1)
end



// =================================================
// Operadores de  kraus para walker perezoso
// con probabilidad arbitraria
// pl  prob. left
// pnm prob no move
// =================================================
function [k1,k2,k3] = KrausLWalk(N,pnm,Nc);

  k1 = eye(N,N);
  k2 = eye(N,N);
  k3 = eye(N,N);
  a = sqrt(1-pnm);
  b = sqrt(2*pnm-1);
  if Nc == "H" then
     op = [1 1 ; 1 -1]./sqrt(2);
  elseif Nc == "S" then
     op = [1 -1; 1 1]./sqrt(2);
  else;
     disp("Error en operdor H o S")
     //quit();
     break;
  end

  for k = 1:2:N;
     k1(k:k+1,k:k+1) = op;
  end

  k2(2:N-1,2:N-1) = k1(1:N-2,1:N-2);
  k1 = k1*a;
  k2 = k2*a;
  k3 = k3*b
end 