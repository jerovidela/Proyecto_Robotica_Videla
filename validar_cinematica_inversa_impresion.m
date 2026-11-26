clear; clc; close all;
run('modelo_robot.m');

qmin = R.qlim(:,1)';  
qmax = R.qlim(:,2)';
a3 = R.links(4).a;  
d4 = R.links(5).d;  
off3 = R.links(4).offset;
fi = atan2(d4, a3);
n = [0; 0; 1];               % boquilla vertical: apunta a -n
rng(1);                      % misma secuencia al azar en cada corrida
N = 300;
error_max = 0;
recuperadas = 0;
hechas = 0;
while hechas < N
    q = qmin + rand(1,7).*(qmax - qmin);
    if abs(q(2)) > pi/2 || sin(q(4) + off3 + fi) <= 0 || q(6) <= 0
        continue;
    end
    q(5) = atan2(sin(q(5)), cos(q(5)));
    q(7) = atan2(sin(q(7)), cos(q(7)));
    hechas = hechas + 1;

    T = R.fkine(q);
    T = T.T;
    p = T(1:3,4);
    z = T(1:3,3);
    e1 = cross(z, [1;0;0]);              % misma base del plano que cinematica_inversa_impresion
    if norm(e1) < 0.1, e1 = cross(z, [0;1;0]); end
    e1 = e1/norm(e1);  
    e2 = cross(z, e1);
    psi0 = atan2(T(1:3,1)'*e2, T(1:3,1)'*e1);

    [q2, ~, info] = cinematica_inversa_impresion(R, p, -z, q(1), [], psi0);
    if ~info.ok, continue; end
    T2 = R.fkine(q2);
    error_max = max(error_max, norm(T2.T - T));
    dif = atan2(sin(q2 - q), cos(q2 - q));
    if max(abs(dif)) < tol, recuperadas = recuperadas + 1; end
end
fprintf('1) %d configuraciones al azar dentro de la rama\n', N);
fprintf('   Error maximo CD(CI(T)) vs T: %.2e (%.1f veces eps)\n', error_max, error_max/eps);
if error_max < tol
    fprintf('   Menor que la tolerancia (%.1e): la pose se reproduce\n', tol);
else
    fprintf('   ATENCION: supera la tolerancia (%.1e)\n', tol);
end
fprintf('   Configuracion original recuperada: %d de %d\n\n', recuperadas, N);

% Poses al azar en la zona del circulo, con psi libre y el carro hasta 1 m adelante o atras
% de la boquilla (mientras imprime la diferencia llega a 0.93 m)
N = 300;
error_pos = 0;
error_dir = 0;
fuera = 0;
for k = 1:N
    p = [2.3 + 1.6*rand; 1.5 + 5.4*rand; z_cama + 0.2*rand];
    eje = randn(3,1);  eje = eje/norm(eje);
    nk = angvec2r(deg2rad(20)*rand, eje) * n;      % hasta 20 grados de la vertical
    q_riel = p(2) + (2*rand - 1);
    [q, ~, info] = cinematica_inversa_impresion(R, p, nk, q_riel);
    if ~info.ok
        fuera = fuera + 1;
        continue;
    end
    T = R.fkine(q);  T = T.T;
    error_pos = max(error_pos, norm(T(1:3,4) - p));
    error_dir = max(error_dir, norm(T(1:3,3) + nk));
end
fprintf('2) %d poses al azar en la zona del circulo con el carro hasta 1 m de la boquilla en Y\n', N);
fprintf('   Error maximo de posicion:  %.2e m (%.1f veces eps)\n', error_pos, error_pos/eps);
fprintf('   Error maximo de direccion: %.2e (%.1f veces eps)\n', error_dir, error_dir/eps);
if error_pos < tol && error_dir < tol
    fprintf('   Menores que la tolerancia (%.1e)\n', tol);
else
    fprintf('   ATENCION: superan la tolerancia (%.1e)\n', tol);
end
fprintf('   Poses no alcanzables: %d de %d\n\n', fuera, N);

% Ejemplo: las soluciones en el punto de inicio del circulo y la que elige la rama
p = [3.1; 3.4; z_cama];
q_riel = p(2);
[q, psi] = cinematica_inversa_impresion(R, p, n, q_riel);
T = R.fkine(q);
Q = cinematica_inversa_brazo(R, T, q_riel);
fprintf('3) Punto [%.1f %.1f %.2f] m, boquilla vertical, riel en %.2f m, psi = %.0f grados\n', p, q_riel, rad2deg(psi));
fprintf('   Sol |    A1     A2     A3     A4     A5     A6 | limites | rama\n');
for k = 1:size(Q,1)
    qk = Q(k,:);
    dentro = all(qk(2:7) >= qmin(2:7) & qk(2:7) <= qmax(2:7));
    if dentro, t1 = '  ok   '; else, t1 = ' fuera '; end
    if max(abs(atan2(sin(qk - q), cos(qk - q)))) < tol, t2 = '<-- elegida'; else, t2 = ''; end
    fprintf('    %d  | %s | %s | %s\n', k, sprintf('%6.1f ', rad2deg(qk(2:7))), t1, t2);
end

figure('Name', 'Configuracion elegida');
R_dibujo.plot(q, 'workspace', [-1.5 4.5 0.5 6.5 -0.2 4.2], opciones_plot{:});
hold on;
plot3(p(1), p(2), p(3), 'o', 'MarkerSize', 7, 'LineWidth', 2);
title('Configuración elegida en el inicio del círculo');
