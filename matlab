%% 从四个球面 4R 旋转矩阵出发，符号消元 h3,h4（用 resultant），
%  推导只含 h1,h2 的闭环方程，并与论文式(6) 对比

clear; clc;

%% 1. 符号变量
syms h1 h2 h3 h4 real
syms alpha12 alpha23 alpha34 alpha41 real
syms t3 t4 real    % 半角变量 t3 = tan(h3/2), t4 = tan(h4/2)

%% 2. 球面 4R 的 3x3 旋转矩阵 Q(h,a) = Rz(h)*Rx(a)
Q = @(h,a) [ ...
    cos(h),                -cos(a)*sin(h),    sin(a)*sin(h); ...
    sin(h),                 cos(a)*cos(h),   -sin(a)*cos(h); ...
    0,                      sin(a),          cos(a)         ...
];

Q21 = Q(h1, alpha12);
Q32 = Q(h2, alpha23);
Q43 = Q(h3, alpha34);
Q14 = Q(h4, alpha41);

%% 3. 闭环矩阵 + 平折条件 alpha34 = pi - alpha12, alpha23 = pi - alpha41
M = Q21 * Q32 * Q43 * Q14;

M_flat = subs(M, ...
    [alpha34,        alpha23], ...
    [pi - alpha12,   pi - alpha41]);

EqMat = simplify(M_flat - eye(3));   % 闭环：EqMat == 0

%% 4. 取三条包含 h3,h4 的标量闭环方程
%   用三条方程去消掉两个未知 (t3,t4)，约束才够。
f1 = simplify(EqMat(3,1));   % = 0
f2 = simplify(EqMat(3,2));   % = 0
f3 = simplify(EqMat(3,3));   % = 0

%% 5. 对 h3,h4 做半角替换：t3 = tan(h3/2), t4 = tan(h4/2)
subs_list = [ sin(h3),            cos(h3),             sin(h4),            cos(h4) ];
repl_list = [ 2*t3/(1+t3^2), (1-t3^2)/(1+t3^2),  2*t4/(1+t4^2), (1-t4^2)/(1+t4^2) ];

g1 = subs(f1, subs_list, repl_list);
g2 = subs(f2, subs_list, repl_list);
g3 = subs(f3, subs_list, repl_list);

% 变成多项式：取分子 = 0
[Num1, ~] = numden(g1);  p1 = expand(Num1);   % p1(t3,t4; h1,h2,alpha)
[Num2, ~] = numden(g2);  p2 = expand(Num2);
[Num3, ~] = numden(g3);  p3 = expand(Num3);

%% 6. 用 resultant 依次消 t3 和 t4

% 先对 t3 求 p1 和 p3 的结式，消掉 t3，得到只含 t4,h1,h2,alpha 的多项式 R13
R13 = resultant(p1, p3, t3);
R13 = expand(R13);

% 再对 t4 求 R13 和 p2 的结式，消掉 t4，得到只含 h1,h2,alpha 的多项式 R
R = resultant(R13, p2, t4);
R = simplify(R);   % 这就是只含 h1,h2 的闭环多项式（可能差一个整体因子）

% 可以稍微因式分解一下，看看结构
R_factored = factor(R);

%% 7. 把 R 改写成 sin/cos 形式（这就是“从矩阵推出来的式(6)”）
eq_h1h2_sc = rewrite(R, 'sincos');
eq_h1h2_sc = simplify(eq_h1h2_sc, 'Steps', 50);

disp('----------------------------------------');
disp('由四个矩阵相乘 + 半角替换 + 結式(resultant)消元 h3,h4 得到的关于 h1,h2 的闭环方程：');
disp('eq_h1h2_sc(h1,h2, alpha12, alpha41) = 0');
disp(eq_h1h2_sc);

%% 8. 构造论文的式(6)，并在同样平折条件下比较差值

% 论文式(6)： A*cos(h1) + B*cos(h2) + C*cos(h1)*cos(h2) + D*sin(h1)*sin(h2) + E = 0
A_th =  cos(alpha23)*sin(alpha12)*sin(alpha41);
B_th =  cos(alpha41)*sin(alpha12)*sin(alpha23);
C_th =  cos(alpha12)*sin(alpha23)*sin(alpha41);
D_th = -sin(alpha23)*sin(alpha41);
E_th = -cos(alpha12)*cos(alpha23)*cos(alpha41) + cos(alpha34);

eq6_th = A_th*cos(h1) + B_th*cos(h2) + ...
         C_th*cos(h1)*cos(h2) + D_th*sin(h1)*sin(h2) + E_th;

% 论文式(6) 也代入平折条件，再比较
eq6_th_flat = subs(eq6_th, ...
    [alpha34,        alpha23], ...
    [pi - alpha12,   pi - alpha41]);

% 如果 R 里面还有高次因子，可以试着把 eq_h1h2_sc 除以一个简单因子再比较；
% 下面直接比较两者差值：
eq_diff = simplify(eq_h1h2_sc - eq6_th_flat);

disp('----------------------------------------');
disp('eq_h1h2_sc 与 论文式(6)（代入平折条件后）的差值 eq_diff = ');
disp(eq_diff);   % 理想情况：eq_diff 被化简为 0（或整体常数 * 0）
