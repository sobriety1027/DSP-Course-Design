function P = goertzel_pow(x, f, fs)
%GOERTZEL_POW 用 Goertzel 递推求任意频率 f 处的 DFT 功率 |X(f)|^2
%   P = GOERTZEL_POW(x, f, fs)
%
%   原理：目标是在任意频率 f 处求 DFT
%         X(f) = sum_{n=0}^{N-1} x(n) * exp(-j*2*pi*f*n/fs)
%   令 w = 2*pi*f/fs，用一对共轭极点 e^(±jw) 构成二阶 IIR：
%         s(n) = x(n) + 2*cos(w)*s(n-1) - s(n-2),   s(-1)=s(-2)=0
%   则可直接导出（推导见课程设计报告第三章）
%         |X(f)|^2 = s^2(N-1) + s^2(N-2) - 2*cos(w)*s(N-1)*s(N-2)
%   该式对任意 w 精确成立——包括 k = f*N/fs 不是整数的"非整 bin"情形，
%   因而可以把检测点精确放在 DTMF 特征频率上，从根上消除栅栏效应。
%   注意：上式右边本身就是 |X(f)|^2，不需要再乘任何归一化系数。
%
%   运算量：N 次乘法 + N 次加法 + 末端 3 次乘法，且只需 2 个寄存器。
%   对比：求同样 M 个频点，若用 FFT 需算出全部 N 点再挑，运算量约 (N/2)log2N 次复数乘法。
%
%   验证（与定义式对比，相对误差应达机器精度量级）：
%     x = randn(1,800);
%     abs(goertzel_pow(x,697,8000) - abs(sum(x.*exp(-1j*2*pi*697*(0:799)/8000)))^2)

N     = numel(x);
w     = 2*pi*f/fs;
coeff = 2*cos(w);

s = filter([1], [1, -coeff, 1], x);         % 递推：分母多项式 1 - 2cos(w)z^-1 + z^-2

P = s(N)^2 + s(N-1)^2 - coeff*s(N)*s(N-1);  % = |X(f)|^2
