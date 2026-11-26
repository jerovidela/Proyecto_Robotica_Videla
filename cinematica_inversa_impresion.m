function [q, psi, info] = cinematica_inversa_impresion(R, p, n, q_riel, q_prev, psi)
% psi es el giro de la boquilla sobre su eje. Si es un numero se usa tal cual; si es un
% intervalo [a b], fminbnd busca adentro el giro de mayor manipulabilidad w = |det J| del brazo;
% si no se da, primero se barre cada 10 grados y se busca alrededor del mejor
if nargin < 5, q_prev = []; end
if nargin < 6, psi = []; end

menos_w = @(ps) -manipulabilidad(R, p, n, q_riel, q_prev, ps);
if isempty(psi)
    g = deg2rad(0:10:350);
    [~, k] = min(arrayfun(menos_w, g));
    psi = g(k) + deg2rad([-10 10]);
end
if numel(psi) == 2
    % TolX = sqrt(eps), la tol de modelo_robot.m: con la de defecto (1e-4 rad) psi sale
    % cortado en escalones que se notan en las aceleraciones
    psi = fminbnd(menos_w, psi(1), psi(2), optimset('TolX', sqrt(eps)));
end
[q, info] = resolver(R, p, n, q_riel, q_prev, psi);
end

function w = manipulabilidad(R, p, n, q_riel, q_prev, psi)
[~, info] = resolver(R, p, n, q_riel, q_prev, psi);
w = info.w;                          % 0 si con ese giro no hay solucion dentro de la rama
end

function [q, info] = resolver(R, p, n, q_riel, q_prev, psi)
qmin = R.qlim(:,1)';
qmax = R.qlim(:,2)';
a3 = R.links(4).a;
d4 = R.links(5).d;
off3 = R.links(4).offset;
fi = atan2(d4, a3);

% Pose completa de la boquilla: z contra la normal de la capa y x girado psi en el plano de la capa
z = -n(:) / norm(n);
e1 = cross(z, [1; 0; 0]);
if norm(e1) < 0.1, e1 = cross(z, [0; 1; 0]); end
e1 = e1 / norm(e1);
e2 = cross(z, e1);
x = cos(psi)*e1 + sin(psi)*e2;
y = cross(z, x);
T = [x y z p(:); 0 0 0 1];

q = nan(1, 7);
info.ok = false;
info.w = 0;
Q = cinematica_inversa_brazo(R, T, q_riel);
for k = 1:size(Q, 1)
    qk = Q(k, :);
    if abs(qk(2)) > pi/2,               continue; end   % hombro de frente
    if sin(qk(4) + off3 + fi) <= 0,     continue; end   % codo arriba
    if qk(6) <= 0,                      continue; end   % A5 positivo

    % A4 y A6 a la vuelta mas cercana a la configuracion anterior
    if ~isempty(q_prev)
        for j = [5 7]
            d = qk(j) - q_prev(j);
            qk(j) = q_prev(j) + atan2(sin(d), cos(d));
        end
    end
    if any(qk < qmin) || any(qk > qmax), continue; end

    J = R.jacob0(qk);
    q = qk;
    info.ok = true;
    info.w = abs(det(J(:, 2:7)));                       % manipulabilidad del brazo
    return;                                             % la rama deja una sola solucion
end
end
