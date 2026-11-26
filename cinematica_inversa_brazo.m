function Q = cinematica_inversa_brazo(R, T, q_riel)

d1 = R.links(2).d;
a1 = R.links(2).a;
a2 = R.links(3).a;
a3 = R.links(4).a;
d4 = R.links(5).d;
d6 = R.links(7).d;
offset3 = R.links(4).offset;

% Pose de la brida vista desde la base del brazo: T06 = inv(base*A_riel) * T * inv(tool)
if isa(T, 'SE3')
    T = T.T;
end
T_base_brazo = R.base.T * R.links(1).A(q_riel).T;
T06 = inv(T_base_brazo) * T * inv(R.tool.T);

% Centro de muñeca: el z de la brida apunta hacia la muñeca (alpha = pi), por eso se suma
p  = T06(1:3,4);
z6 = T06(1:3,3);
pw = p + d6*z6;

% Antebrazo efectivo recto de largo L, girado fi por el offset a3 del codo
L  = sqrt(a3^2 + d4^2);
fi = atan2(d4, a3);

Q = [];
for hombro = [1 -1]         % 1: de frente al punto, -1: de espaldas
    % Si la muñeca esta sobre el eje A1 cualquier A1 sirve: atan2 da 0 y se sigue con ese
    q1 = atan2(hombro*pw(2), hombro*pw(1));

    % Muñeca en el plano del brazo, desde el eje A2 (y hacia abajo por la DH)
    x = hombro*sqrt(pw(1)^2 + pw(2)^2) - a1;
    y = d1 - pw(3);

    % Teorema del coseno en el triangulo brazo - antebrazo
    c = (x^2 + y^2 - a2^2 - L^2) / (2*a2*L);
    if abs(c) > 1 + sqrt(eps)
        continue;           % fuera de alcance
    end
    c = min(max(c, -1), 1); % brazo estirado: por redondeo c puede pasar apenas de 1

    for codo = [1 -1]
        beta = codo*acos(c);                                  % theta3 + fi
        theta3 = beta - fi;
        theta2 = atan2(y, x) - atan2(L*sin(beta), a2 + L*cos(beta));

        q2 = atan2(sin(theta2), cos(theta2));
        q3 = theta3 - offset3;
        q3 = atan2(sin(q3), cos(q3));

        % Orientacion: R36 es la rotacion que le falta hacer a la muñeca
        T03 = R.A(2:4, [q_riel q1 q2 q3 0 0 0]);
        R36 = T03.R' * T06(1:3,1:3);

        % Sin el giro fijo Rx(pi): M = Rz(q4)*Rx(pi/2)*Rz(q5)*Rx(-pi/2)*Rz(q6)
        Rx_pi = [1 0 0; 0 -1 0; 0 0 -1];
        M = R36 * Rx_pi;

        s5 = sqrt(M(1,3)^2 + M(2,3)^2);
        for muneca = [1 -1]     % signo de sin(q5)
            q5 = atan2(muneca*s5, M(3,3));
            if s5 < sqrt(eps)
                % Muñeca singular (A5 = 0): M = Rz(q4 + q6) y solo se conoce la suma.
                % Se toma A4 = 0 (A5 = 180 queda fuera de los limites)
                q4 = 0;
                q6 = atan2(M(2,1), M(1,1));
            else
                q4 = atan2(-muneca*M(2,3), -muneca*M(1,3));
                q6 = atan2(-muneca*M(3,2),  muneca*M(3,1));
            end

            Q = [Q; q_riel q1 q2 q3 q4 q5 q6];
        end
    end
end
end
