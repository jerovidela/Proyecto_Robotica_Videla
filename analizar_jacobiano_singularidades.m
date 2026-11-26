if ~exist('trayectoria.mat', 'file'), run('generar_trayectoria_circulo.m'); end
clear; clc; close all;
run('modelo_robot.m');

qmin = R.qlim(:,1)';
qmax = R.qlim(:,2)';
a2 = R.links(3).a;
a3 = R.links(4).a;
d4 = R.links(5).d;
off3 = R.links(4).offset;
L = sqrt(a3^2 + d4^2);
fi = atan2(d4, a3);

% Jacobiano geometrico columna a columna, en el TCP y en el centro de muñeca
q = [2, deg2rad([20 -60 100 30 -60 -20])];
T = R.fkine(q);
p_tcp = T.t;
Tw = R.base * R.A(1:6, q);
p_w = Tw.t;

J = zeros(6, 7);
Jw = zeros(6, 7);
T_ant = R.base;                                   % marco {0}
for i = 1:7
    Rm = T_ant.R;
    z = Rm(:, 3);
    o = T_ant.t;
    if R.links(i).isprismatic()
        J(:, i)  = [z; 0; 0; 0];
        Jw(:, i) = [z; 0; 0; 0];
    else
        J(:, i)  = [cross(z, p_tcp - o); z];
        Jw(:, i) = [cross(z, p_w - o); z];
    end
    T_ant = T_ant * R.links(i).A(q(i));
end
J0 = R.jacob0(q);
Jb = J(:, 2:7);                                   % brazo solo (6x6)
fprintf('1) Jacobiano geometrico a mano, q brazo = %s grados\n', mat2str(round(rad2deg(q(2:7)))));
fprintf('   Diferencia con jacob0: %.2e (%.1f veces eps)\n', norm(J - J0), norm(J - J0)/eps);
fprintf('   J sistema: %dx%d, rango %d -> %d GDL redundante\n', size(J), rank(J, tol), 7 - rank(J, tol));
fprintf('   J brazo: 6x6, rango %d, det = %.4f en el TCP y %.4f en la muñeca\n\n', ...
        rank(Jb, tol), det(Jb), det(Jw(:, 2:7)));

% Singularidades analiticas: producto DH simbolico del brazo (sin la base)
syms t1 t2 t3 t4 t5 real
A = @(th, d, a, al) [cos(th) -sin(th)*cos(al)  sin(th)*sin(al) a*cos(th);
                     sin(th)  cos(th)*cos(al) -cos(th)*sin(al) a*sin(th);
                     0        sin(al)          cos(al)         d;
                     0        0                0               1];
ts = [t1 t2 t3 t4 t5];
T = sym(eye(4));
Tk = cell(1, 5);
for i = 1:5
    Li = R.links(i + 1);                              % A1 ... A5
    T = T * A(ts(i) + sym(Li.offset), sym(Li.d), sym(Li.a), sym(Li.alpha));
    Tk{i} = T;
end
pw = simplify(Tk{4}(1:3, 4));                         % centro de muñeca
J11 = simplify(jacobian(pw, [t1 t2 t3]));
det11 = simplify(det(J11));
r_w = simplify(pw(1)*cos(t1) + pw(2)*sin(t1));        % distancia de la muñeca al eje A1
beta = t3 + sym(off3) + atan(sym(d4)/sym(a3));        % angulo del codo
cociente = simplify(det11 / (sin(beta) * r_w));
z3 = Tk{3}(1:3, 3);
z4 = Tk{4}(1:3, 3);
z5 = Tk{5}(1:3, 3);
det22 = simplify(det([z3 z4 z5]));
A3_codo = rad2deg(-off3 - fi);
fprintf('2) Singularidades analiticas\n');
fprintf('   det(J11) / (sin(beta) * r_w) = %s   (a2*L = %.4f)\n', char(vpa(cociente, 5)), a2*L);
fprintf('   det(J22) = %s\n', char(det22));
fprintf('   Codo:    sin(beta) = 0 -> A3 = %.1f grados (estirado) o %.1f grados (fuera de limites)\n', A3_codo, A3_codo + 180);
fprintf('   Hombro:  r_w = 0, centro de muñeca sobre el eje A1\n');
fprintf('   Muñeca:  sin(A5) = 0, A4 y A6 alineados\n\n');

% Verificacion numerica de las tres singularidades
q_mun = [2, deg2rad([0 -60 100 30 0 0])];
q_cod = [2, deg2rad([0 -30 A3_codo 0 -60 0])];
% Hombro: A3 que deja la muñeca sobre el eje A1 con A2 = -120
radial = @(q3) [1 0 0] * reshape(transl(R.base * R.A(1:6, [2 0 deg2rad(-120) q3 0 0 0])), 3, 1);
q3s = linspace(qmin(4), qmax(4), 200);
r = arrayfun(radial, q3s);
k = find(r(1:end-1) .* r(2:end) < 0, 1);
q3h = fzero(radial, q3s([k k+1]));
q_hom = [2, deg2rad([0 -120]), q3h, deg2rad([0 -60 0])];

posturas = {q_mun, 'Muñeca (A5 = 0)'; q_cod, 'Codo (brazo estirado)'; ...
            q_hom, 'Hombro (muñeca sobre A1)'; q, 'Postura de trabajo'};
fprintf('3) Verificacion numerica (cero numerico: |det| < tol = %.1e)\n', tol);
fprintf('   %-26s %-34s %10s %10s %6s\n', 'Postura', 'q brazo [grados]', '|det|', 'cond', 'rango');
for k = 1:4
    qk = posturas{k, 1};
    Jk = R.jacob0(qk);
    Jk = Jk(:, 2:7);
    fprintf('   %-26s %-34s %10.2e %10.2e %6d\n', posturas{k, 2}, ...
            mat2str(round(rad2deg(qk(2:7)), 1)), abs(det(Jk)), cond(Jk), rank(Jk, tol));
end
figure('Name', 'Singularidades');
for k = 1:3
    subplot(1, 3, k);
    Rk = SerialLink(R_dibujo, 'name', sprintf('postura %d', k));    % copia: plot mueve el robot que ya tiene el mismo nombre
    Rk.plot(posturas{k, 1}, 'workspace', [-0.5 4 -0.2 3 0 4.5], opciones_plot{:});
    title(posturas{k, 2}, 'FontWeight', 'normal');
end
fprintf('   jsingu en la singularidad de muñeca:\n');
Jk = R.jacob0(q_mun);
jsingu(Jk(:, 2:7));
fprintf('\n');

% Manipulabilidad w = |det(J brazo)| y numero de condicion mientras imprime (HOME tiene A5 = 0,
% singularidad de muñeca, pero la ida y la vuelta se hacen con jtraj y no usan el jacobiano)
load('trayectoria.mat');
Qi = Q(imprimiendo, :);
ti = t(imprimiendo);
N = numel(ti);
w = zeros(N, 1);
kappa = zeros(N, 1);
for i = 1:N
    Jt = R.jacob0(Qi(i, :));
    w(i) = abs(det(Jt(:, 2:7)));
    kappa(i) = cond(Jt(:, 2:7));
end
fprintf('4) Circulo: %d puntos\n', N);
fprintf('   Manipulabilidad del brazo: min %.2f, media %.2f (postura de trabajo %.2f)\n', ...
        min(w), mean(w), abs(det(Jb)));
fprintf('   Numero de condicion:       max %.1f, media %.1f\n', max(kappa), mean(kappa));
fprintf('   Distancia minima a un limite articular: %.1f %% del recorrido\n', ...
        100 * min(min(min(Qi - qmin, qmax - Qi) ./ (qmax - qmin))));

figure('Name', 'Jacobiano en la trayectoria');
subplot(2, 1, 1);
plot(ti, w, 'LineWidth', 1.2);
grid on; ylabel('w = |det(J_{brazo})| [m^3]');
title('Manipulabilidad del brazo mientras imprime');
subplot(2, 1, 2);
plot(ti, kappa, 'LineWidth', 1.2);
grid on; xlabel('Tiempo [s]'); ylabel('cond(J_{brazo})');
title('Número de condición del jacobiano del brazo');
