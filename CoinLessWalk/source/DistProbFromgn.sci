// =================================================
//  nCk(a,b)
//  - Devuelve 0 si a o b no son enteros, o si b<0 o b>a
//  - Asume a >= 0 entero, b entero
// =================================================
function c = nCk(a, b)
    // comprobar enteridad
    if a ~= floor(a) | b ~= floor(b) then
        c = 0;
        return;
    end

    // Ceros
    if a < 0 | b < 0 | b > a then
        c = 0;
        return;
    end

    // Caso trivial
    if b == 0 | b == a then
        c = 1;
        return;
    end

    // Usar simetría para multiplicar el facetorial
    k = min(b, a - b);
    c = 1;
    for i = 1:k
        c = c * (a - k + i) / i;
    end
endfunction


// =================================================
//  S1(k,n,x)
//  S1(k) = sum_{p=0}^{k/2} C(k/2,p) * (-1)^p / 2^{3p} * nCk(a,b)
//  con a = n - k + 2*p
//       b = (n - k + 2*p + x)/2
// =================================================
function s = S1(k, n, x)
    s = 0;
    K2 = k/2;

    for p = 0:K2
        Cbin = nCk(K2, p);
        pow1 = 2^(p*3);

        a = n - k + 2*p;
        b = (n - k + 2*p + x)/2;

        termbin = nCk(a, b);

        s = s + Cbin*((-1)^p)/pow1 * termbin;
    end
endfunction


// =================================================
//  S2(k,n,x)
//  S2(k) = sum_{p=0}^{ (k-1)/2} nCk((k-1)/2,p) * (-1)^p / 2^{3p}
//            * [ 0.5*nCk(a,(a+x-1)/2) - 0.5*nCk(a,(a+x+1)/2) + nCk(a,(a+x)/2) ]
//  con a = n - k + 2*p
// =================================================
function s = S2(k, n, x)
    s = 0;
    K2m = (k - 1) / 2;

    for p = 0:K2m
        Cbin = nCk(K2m, p);
        denom = 2^(p*3);

        a = n - k + 2*p;

        // índices interiores (pueden no ser enteros -> nchoose_safe devuelve 0)
        k1 = (a + x - 1)/2;
        k2 = (a + x + 1)/2;
        k3 = (a + x)/2;

        term_inner = 0.5*nCk(a, k1) - 0.5*nCk(a, k2) + nCk(a, k3);

        s = s + Cbin*((-1)^p)/denom*term_inner;
    end
endfunction


// =================================================
//  F(n,x)
//  F(n,x) = 1/2^(3n+1) * sum_{k=0}^n C(n,k) 2^(3k) [ (1+(-1)^k) S1^2 + (1-(-1)^k)/2 * S2^2 ]
// =================================================
function val = F(n, x)

    pow1 = 2^(3*n+1);
    suma = 0;
    for k = 0:n
        Cnk = nCk(n, k);
        pow2 = 2^(3*k);

        S1k = S1(k, n, x);
        S2k = S2(k, n, x);

        term = Cnk*pow2* ( (1+(-1)^k)*S1k^2 + (1-(-1)^k)/2*S2k^2 );
        suma = suma + term;
    end

    val = suma/pow1 ;
endfunction


// -----------------------------
// Ejemplo de uso:
// disp(F(5,2));   // calcula F(n=5, x=2)
// -----------------------------

