clear; clc; close all;
run('modelo_robot.m');

qmin = R.qlim(:,1)';
qmax = R.qlim(:,2)';

q_ejemplo = [2.0, deg2rad([20 -60 100 30 45 -20])];
T = R.fkine(q_ejemplo);
Q = cinematica_inversa_brazo(R, T, q_ejemplo(1));

fprintf('1) Soluciones para la pose de q = %s grados (riel en %.1f m)\n', mat2str(round(rad2deg(q_ejemplo(2:7)))), q_ejemplo(1));
fprintf('   Sol |    A1     A2     A3     A4     A5     A6 | limites | error pos [m] (veces eps)\n');
for k = 1:size(Q,1)
    q = Q(k,:);
    dentro = all(q >= qmin & q <= qmax);
    error_pos = norm(R.fkine(q).t - T.t);
    if dentro, texto = '  ok   '; else, texto = ' fuera '; end
    fprintf('    %d  | %s | %s | %.1e (%.1f)\n', k, sprintf('%6.1f ', rad2deg(q(2:7))), texto, error_pos, error_pos/eps);
end

rng(1);                      % misma secuencia al azar en cada corrida
N = 500;
error_max = 0;
encontradas = 0;

for n = 1:N
    q = qmin + rand(1,7).*(qmax - qmin);
    T = R.fkine(q);
    Q = cinematica_inversa_brazo(R, T, q(1));

    for k = 1:size(Q,1)
        Tk = R.fkine(Q(k,:));
        error_max = max(error_max, norm(Tk.T - T.T));
    end

    % diferencia llevada a [-pi, pi]: A4 y A6 giran mas de una vuelta
    dif = Q - q;
    dif = atan2(sin(dif), cos(dif));
    if min(max(abs(dif), [], 2)) < tol
        encontradas = encontradas + 1;
    end
end

fprintf('\n2) Validacion con %d configuraciones al azar\n', N);
fprintf('   Error maximo CD(CI(T)) vs T: %.2e (%.1f veces eps)\n', error_max, error_max/eps);
if error_max < tol
    fprintf('   Menor que la tolerancia (%.1e): todas las soluciones reproducen la pose\n', tol);
else
    fprintf('   ATENCION: supera la tolerancia (%.1e)\n', tol);
end
fprintf('   Configuracion original entre las soluciones: %d de %d\n', encontradas, N);

% HOME tiene A5 = 0 (muñeca singular): solo se conoce A4 + A6 y la funcion toma A4 = 0
q_home = [0 0 -pi/2 pi/2 0 0 0];
T = R.fkine(q_home);
Q = cinematica_inversa_brazo(R, T, 0);
error_max = 0;
for k = 1:size(Q,1)
    Tk = R.fkine(Q(k,:));
    error_max = max(error_max, norm(Tk.T - T.T));
end
fprintf('\n3) HOME (A5 = 0): %d soluciones, error maximo %.2e (%.1f veces eps)\n', size(Q,1), error_max, error_max/eps);

% Esquema de la solucion para la configuracion de ejemplo
q = q_ejemplo;
pts = zeros(3, 7);                         % origenes de los marcos {1} a {7}
for k = 1:7
    Tk = R.base * R.A(1:k, q);
    pts(:,k) = Tk.t;
end
u = pts(:,5) - pts(:,1);                   % direccion horizontal del brazo
u(3) = 0;
u = u / norm(u);
r = u' * (pts - pts(:,1));                 % 'distancia al eje A1
z = pts(3,:);

figure('Name', 'Triangulo del brazo');
plot([0 0], [0 z(2)+0.3], 'k-.'); hold on;                                  % eje A1
plot(r(1:2), z(1:2), 'k-', 'LineWidth', 1);
plot(r(2:3), z(2:3), 'k-', 'LineWidth', 2.5);                               % brazo a2
plot(r(3:5), z(3:5), '-', 'Color', [0.65 0.65 0.65], 'LineWidth', 2.5);     % antebrazo real a3, d4
plot(r([3 5]), z([3 5]), 'k--', 'LineWidth', 1.2);                          % antebrazo efectivo L
plot(r([2 5]), z([2 5]), 'k:');                                             % hombro - muñeca
plot(r(1:5), z(1:5), 'ko', 'MarkerFaceColor', 'w', 'MarkerSize', 5);
text(mean(r(2:3)) - 0.3, mean(z(2:3)), 'a_2');
text(mean(r([3 5])) - 0.05, mean(z([3 5])) - 0.25, 'L');
text(r(4) - 0.05, z(4) + 0.18, 'a_3');
text(mean(r(4:5)) + 0.05, mean(z(4:5)) + 0.15, 'd_4');
text(r(3) + 0.3, z(3) + 0.18, '\beta, \phi');
text(r(2) + 0.12, z(2) - 0.12, '\theta_2');
text(r(5) - 0.1, z(5) - 0.18, 'p_w');
text(0.05, z(2) + 0.25, 'eje A1');
axis equal; grid on;
axis([-0.3 max(r) + 0.4 -0.6 max(z) + 0.6]);
xlabel('Distancia al eje A1 [m]'); ylabel('Z [m]');
title('Posición: brazo y antebrazo');
