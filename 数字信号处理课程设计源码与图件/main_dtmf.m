%% main_dtmf.m  —— DTMF 双音多频信号的生成与解码：一键复现主程序
%  数字信号处理课程设计 (对应教材第 2/3/4 章: 正弦信号与系统响应、DFT、FFT 与 Goertzel)
%  运行: 把本文件与 gen_dtmf.m / goertzel_pow.m / decode_dtmf.m 放同一目录, 直接运行本文件。
%  图件自动弹出并保存为 figs/fig*.png。
clear; close all; clc;
rng(2026);                      % 固定随机种子, 保证每次运行结果一致
addpath(pwd);
if ~exist('figs', 'dir'), mkdir('figs'); end

%% ---------- 0. 全局参数 ----------
fs      = 8000;                 % 采样率 Hz
keyDur  = 0.100;                % 每键 100 ms
gap     = 0.050;                % 键间隔 50 ms
NFFT    = 1024;                 % 对比用 FFT 点数
gammaG  = 6;                    % 组内比门限 dB
gammaF  = 8;                    % 峰底比门限 dB
DIAL    = '1590791#*4';         % 拨号序列: 覆盖 4 行 x 3 主列全部特征频率, 含 * 与 #
ROW = [697 770 852 941]; COL = [1209 1336 1477 1633]; ALLF = [ROW COL];
nk = round(keyDur * fs); ng = round(gap * fs);

draw_system_diagram;            % 图1 系统总体框图

%% ---------- 1. 算法正确性校验: Goertzel 必须严格等于 DFT ----------
% 1a) 与 DFT 定义式比较 (8 频点 x N=800/1024, 含非整 bin)
errA = 0;
for N = [800 1024]
    for f = ALLF
        x = randn(1, N);
        Xdef = sum(x .* exp(-1j*2*pi*f*(0:N-1)/fs));
        errA = max(errA, abs(goertzel_pow(x,f,fs) - abs(Xdef)^2) / abs(Xdef)^2);
    end
end
% 1b) 与教材整 bin DFT 定义 X(k)=sum x(n)W_N^{kn} 比较 (取 f = k*fs/N)
x0 = randn(1, 800); errB = 0;
for kb = [69 98 109 120 155 171 189 209]
    Xk   = sum(x0 .* exp(-1j*2*pi*kb*(0:799)/800));
    errB = max(errB, abs(goertzel_pow(x0, kb*fs/800, fs) - abs(Xk)^2)/abs(Xk)^2);
end
fprintf('[校验A] Goertzel vs DFT定义式     最大相对误差 = %.3e\n', errA);
fprintf('[校验B] Goertzel vs 教材整binDFT  最大相对误差 = %.3e\n', errB);

%% ---------- 2. 生成拨号序列并画图 (图2) ----------
[x, starts, nk, ng] = gen_dtmf(DIAL, fs, keyDur, gap, 1);
% 1c) 单频正弦检验主峰是否等于理论 N^2/4 (取第 1 键"1"低频主峰)
PC = goertzel_pow(x(starts(1)+1 : starts(1)+nk), ROW(1), fs);
fprintf('[校验C] 键"1"低频主峰 = %.1f, 理论 N^2/4 = %d, 偏差 = %.4f dB\n', ...
        PC, nk^2/4, 10*log10(PC/(nk^2/4)));
t = (0:numel(x)-1)/fs;
figure('Name','时域波形','Position',[60 60 900 480]);
subplot(2,1,1); plot(t, x, 'LineWidth', .6); grid on;
xlabel('时间 t / s'); ylabel('幅度 / 归一化');
title(sprintf('(a) 拨号序列「%s」时域波形 (fs=%g kHz, 共 %d 点 / %.2f s)', DIAL, fs/1e3, numel(x), t(end)));
for i = 1:numel(DIAL)
    xline((i-1)*(nk+ng)/fs, '--', 'Color', [0.65 0.65 0.65]);
    text((i-1)*(nk+ng)/fs, 1.8, DIAL(i), 'Color', 'r', 'FontWeight', 'bold');
end
subplot(2,1,2);
n = 0:nk-1; seg = x(1:nk);
plot(n/fs*1e3, seg, 'LineWidth', .7); hold on;
plot(n/fs*1e3, sin(2*pi*697*n/fs), '--', 'LineWidth', .6);
plot(n/fs*1e3, sin(2*pi*1209*n/fs), '-.', 'LineWidth', .6);
xlim([0 12]); grid on; xlabel('时间 t / ms'); ylabel('幅度 / 归一化');
legend('合成双音 s(n)', '低频分量 697 Hz', '高频分量 1209 Hz', 'Location', 'best');
title('(b) 第 1 键「1」前 12 ms 局部放大');
saveas(gcf, fullfile('figs','fig02_拨号序列时域波形.png'));

%% ---------- 3. 短时频谱 (语谱图), 直观看到双音轨迹 (图3) ----------
[Sw, fw, tw] = spectrogram(x, hann(256), 192, 1024, fs);
figure('Name','短时频谱');
Db = 10*log10(abs(Sw).^2 + 1e-14); Db(Db < max(Db(:))-70) = max(Db(:))-70;
pcolor(tw, fw, Db); shading interp; colormap hot; hold on;
set(gca,'YLim',[300 1900],'YDir','normal'); c=colorbar; ylabel(c,'短时功率 / dB');
xlabel('时间 t / s'); ylabel('频率 f / Hz');
title(sprintf('短时功率谱 (256 点 Hann 窗, 重叠 75%%, 频率间隔 %g Hz)', fs/1024));
KEYTAB = {'1','2','3','A'; '4','5','6','B'; '7','8','9','C'; '*','0','#','D'};
keyRow = zeros(1,numel(DIAL)); keyCol = keyRow;
for i = 1:numel(DIAL)
    [tf, loc] = ismember(DIAL(i), KEYTAB);
    [keyRow(i), keyCol(i)] = ind2sub(size(KEYTAB), loc);
end
for i = 1:numel(DIAL)
    t0=(i-1)*(nk+ng)/fs; t1=t0+keyDur;
    plot([t0 t1],[ROW(keyRow(i)) ROW(keyRow(i))],'c','LineWidth',1.5); hold on;
    plot([t0 t1],[COL(keyCol(i)) COL(keyCol(i))],'y','LineWidth',1.5);
    text((t0+t1)/2, 1810, DIAL(i), 'Color','w','FontWeight','bold','HorizontalAlignment','center');
end
saveas(gcf, fullfile('figs','fig03_短时频谱.png'));

%% ---------- 4. 栅栏效应与加窗偏差 (图4, 表3) ----------
fprintf('\n[栅栏效应] NFFT=%d 时各特征频率的 bin 位置:\n', NFFT);
kpos = ALLF*NFFT/fs;
for j = 1:8
    fprintf('   f=%4.0f Hz -> k=%9.4f  偏离 %+0.4f bin (%+0.2f Hz)\n', ...
            ALLF(j), kpos(j), kpos(j)-round(kpos(j)), (kpos(j)-round(kpos(j)))*fs/NFFT);
end
ideal = nk^2/4;
rectErr = zeros(1,8); hamErr = zeros(1,8); hanErr = zeros(1,8);
for j = 1:8
    f  = ALLF(j);
    xs = sin(2*pi*f*(0:nk-1)/fs);
    kb = round(f*NFFT/fs)+1;
    Pr = abs(fft(xs, NFFT)).^2;
    Ph = abs(fft(xs .* hamming(nk)', NFFT)).^2 * (nk/sum(hamming(nk)))^2;
    Pn = abs(fft(xs .* hann(nk)',    NFFT)).^2 * (nk/sum(hann(nk)))^2;
    rectErr(j) = 10*log10(Pr(kb)/ideal);
    hamErr(j)  = 10*log10(Ph(kb)/ideal);
    hanErr(j)  = 10*log10(Pn(kb)/ideal);
end
fprintf('   矩形窗最近bin功率偏差 / dB: '); fprintf('%6.2f', rectErr); fprintf('\n');
fprintf('   Hamming 窗对应偏差        : '); fprintf('%6.2f', hamErr);  fprintf('\n');
fprintf('   Hanning 窗对应偏差        : '); fprintf('%6.2f', hanErr);  fprintf('\n');

% 图4: 单键幅度谱加窗对比 + 8 个特征频率的栅栏偏差
dispN = 4096; ff = (0:dispN/2)*fs/dispN;
Xr = abs(fft(seg, dispN));
Xh = abs(fft(seg .* hamming(nk)', dispN)) * nk/sum(hamming(nk));
figure('Name','幅度谱与栅栏效应','Position',[60 60 1100 440]);
subplot(1,2,1);
plot(ff, 20*log10(Xr(1:dispN/2+1)/max(Xr) + 1e-12), 'LineWidth', .9); hold on;
plot(ff, 20*log10(Xh(1:dispN/2+1)/max(Xh) + 1e-12), '--', 'LineWidth', .9);
for f0 = ALLF
    xline(f0, ':', 'Color', [0.5 0.5 0.5]);
    text(f0, 3, num2str(f0), 'Rotation', 90, 'FontSize', 6.5, 'HorizontalAlignment', 'center');
end
xlim([560 1790]); ylim([-95 13]); set(gca,'YTick',[-90 -60 -30 0]); grid on;
xlabel('频率 f / Hz'); ylabel('归一化幅度 / dB');
title(sprintf('(a) 键「%s」800 点幅度谱（补零至 %d 点显示）', DIAL(1), dispN));
legend({'矩形窗（直接截断）','Hamming 窗'}, 'Location', 'south', 'FontSize', 8);
subplot(1,2,2);
xh = 1:8; wd = 0.38;
bar(xh - wd/2, kpos - round(kpos), wd); hold on;
bar(xh + wd/2, rectErr, wd); yline(0, 'Color', [0.2 0.2 0.2]);
set(gca,'XTick',xh,'XTickLabel',arrayfun(@num2str,ALLF,'UniformOutput',false),'FontSize',8);
xlabel('8 个 DTMF 特征频率 / Hz'); ylabel('偏差 / bin 或 dB'); grid on;
title(sprintf('(b) %d 点 FFT 的栅栏效应：特征频率均不落在整 bin 上', NFFT));
legend({'k 值偏离整数的程度 / bin','矩形窗最近 bin 功率偏差 / dB'}, 'Location', 'southwest', 'FontSize', 7.5);
saveas(gcf, fullfile('figs','fig04_幅度谱与栅栏效应.png'));

%% ---------- 5. 干净信号解码 (双门限, 表4) ----------
[got, stat, Eall] = decode_dtmf(x, starts, nk, fs, gammaG, gammaF);
fprintf('\n[干净信号解码] 发出 %-12s 收到 %-12s  正确率 %.1f%%\n', DIAL, got, ...
        100*sum(got==DIAL)/numel(DIAL));

% 表4: 逐键诊断 (每个不同按键取首次出现位置)
[~, firstIdx] = unique(DIAL, 'stable');
fprintf('\n[表4 逐键诊断] 发出键  fL/Hz  fH/Hz   主峰能量(低/高)      组内比g(低/高)/dB   峰底比f(低/高)/dB   解出\n');
for ii = firstIdx.' % 按序列出现顺序
    segi = x(starts(ii)+1 : starts(ii)+nk);
    EL = zeros(1,4); EH = zeros(1,4);
    for k = 1:4
        EL(k) = goertzel_pow(segi, ROW(k), fs);
        EH(k) = goertzel_pow(segi, COL(k), fs);
    end
    st = stat(ii,:);
    fprintf('   %s     %4.0f   %4.0f   %8.0f / %-8.0f  %6.1f / %6.1f     %6.1f / %6.1f     %s\n', ...
            DIAL(ii), ROW(st(1)), COL(st(2)), max(EL), max(EH), st(3), st(4), st(5), st(6), got(ii));
end

% 单键检测量条形图: 无噪 / 0 dB / -14 dB (图5)
y0  = awgn_keypower(x, starts, nk, 0,   fs);
ym  = awgn_keypower(x, starts, nk, -14, fs);
figure('Name','检测量','Position',[80 80 900 330]);
ttls = {'无噪声', 'SNR=0 dB', 'SNR=-14 dB'};
for q = 1:3
    subplot(1,3,q);
    swg = {x, y0, ym};
    sg  = swg{q}(starts(1)+1 : starts(1)+nk);
    Ed  = zeros(1,8);
    for k=1:4
        Ed(k)   = goertzel_pow(sg, ROW(k), fs);
        Ed(4+k) = goertzel_pow(sg, COL(k), fs);
    end
    Ed = 10*log10(Ed/ max(Ed(1:4)) + realmin);
    hb = bar(Ed, 'FaceColor', 'flat'); hold on;
    hb.CData = repmat([0.12 0.37 0.65], 8, 1);
    hb.CData([1 5], :) = repmat([0.04 0.18 0.45], 2, 1);   % 真实双音(697/1209 Hz)深蓝
    yline(gammaG,'r--');
    set(gca,'XTickLabel',arrayfun(@num2str,ALLF,'UniformOutput',false),'FontSize',7.5);
    xlabel('特征频率 / Hz'); grid on;
    title(ttls{q});
end
ylabel('Goertzel 检测量 10\cdotlog10|X(f)|^2 / dB'); ylim([-60 12]);
saveas(gcf, fullfile('figs','fig05_检测量对比.png'));

%% ---------- 6. 蒙特卡洛: SNR - 正确率曲线 (图6 表5) ----------
NT   = 300;                         % 每个 SNR 点的试验次数
snrV = -26:2:10;
accK = zeros(size(snrV)); accS = zeros(size(snrV));
noisy12 = cell(1, NT);              % 保存 SNR=-12 dB 的含噪信号, 供第 7 节复用
for s = 1:numel(snrV)
    okk = 0; oks = 0;
    for i = 1:NT
        [xs, sts] = gen_dtmf(DIAL, fs, keyDur, gap, 1);
        yr = awgn_keypower(xs, sts, nk, snrV(s), fs);
        if snrV(s) == -12, noisy12{i} = yr; end
        gr = decode_dtmf(yr, sts, nk, fs, gammaG, gammaF);
        ncorrect = sum(gr == DIAL);
        okk = okk + ncorrect; oks = oks + (ncorrect == numel(DIAL));
    end
    accK(s) = okk/(NT*numel(DIAL))*100;
    accS(s) = oks/NT*100;
    fprintf('   SNR=%6.1f dB  按键级 %6.2f%%  序列级 %6.2f%%\n', snrV(s), accK(s), accS(s));
end
% 理论预测: 处理增益 G=10*lg(N/4); 峰底比门限等效输入要求
Gth    = 10*log10(nk/4);
H3     = 1 + 1/2 + 1/3;                    % 组内 4 bin 取最大值 -> 次峰期望抬升
reqG   = gammaG + 10*log10(H3) - Gth;
reqF   = gammaF + 10*log10(log(2)) - Gth;   % median(E)≈0.693*N*sigma^2, 修正 -1.59 dB
predSnr= max(reqG, reqF);
halfK  = interp50(snrV, accK);
halfS  = interp50(snrV, accS);
fprintf('   理论处理增益 %.2f dB; 组内比要求 %.2f dB, 峰底比要求 %.2f dB -> 预测失效点 %.2f dB\n', ...
        Gth, reqG, reqF, predSnr);
fprintf('   实测 50%% 工作点: 按键级 %.2f dB (与预测差 %.2f dB), 序列级 %.2f dB\n', ...
        halfK, halfK - predSnr, halfS);
figure('Name','性能曲线');
plot(snrV, accK,'-o', snrV, accS,'-s', 'LineWidth',1.4); grid on;
xlabel(sprintf('输入信噪比 SNR / dB (按键音段功率定义, N=%d 点)', nk));
ylabel('解码正确率 / %'); ylim([-4 104]);
legend('按键级正确率','序列级(整串全对)正确率','Location','southeast');
xline(predSnr,'-.','理论预测','Color',[0.12 0.52 0.29],'DisplayName','理论预测');
xline(halfK,':','实测50%点','Color',[0.12 0.37 0.65],'DisplayName','实测50%点');
title(sprintf('加性高斯白噪声下的解码性能 (蒙特卡洛 %d 次/点)', NT));
saveas(gcf, fullfile('figs','fig06_SNR正确率曲线.png'));

%% ---------- 7. 判决门限灵敏度 (复用第 6 节 SNR=-12 dB 样本, 图7) ----------
fprintf('\n[门限灵敏度] 固定 SNR=-12 dB:\n');
gV = [0 2 4 6 8 10 12 14 16 20 25]; ac = zeros(size(gV));
sts = (0:numel(DIAL)-1) * (nk + ng);
for q = 1:numel(gV)
    tot = 0;
    for i = 1:NT
        gr = decode_dtmf(noisy12{i}, sts, nk, fs, gV(q), gammaF);
        tot = tot + sum(gr == DIAL);
    end
    ac(q) = tot/(NT*numel(DIAL))*100;
    fprintf('   gamma_g=%3d dB -> 正确率 %6.2f%%\n', gV(q), ac(q));
end
figure('Name','门限灵敏度'); plot(gV, ac,'-o','LineWidth',1.4); grid on;
xlabel('组内比判决门限 gamma_G / dB'); ylabel('按键级解码正确率 / %');
xline(gammaG,'--'); title('判决门限灵敏度 (SNR=-12 dB)');
saveas(gcf, fullfile('figs','fig07_门限灵敏度.png'));

%% ---------- 8. 运算量对比 (表7) ----------
M = 8;                                            % 需要检测的特征频率个数
gM = M*(nk+3);  gA = M*(nk+1);                    % Goertzel: 每频点 N 乘 + N 加 + 末端 3 乘 1 加
fM = M*2*nk;    fA = M*2*(nk-1);                  % 定义式 DFT: 每点 2N 实乘 + 2(N-1) 实加
wM = floor(2.5*nk*log2(nk));  wA = floor(5*nk*log2(nk));    % FFT 800 点 + 加窗
pM = 2.5*NFFT*log2(NFFT);     pA = 5*NFFT*log2(NFFT);      % FFT 补零至 1024 点
fprintf('\n[表7 运算量] N=%d, M=%d\n', nk, M);
fprintf('   方案                    实数乘法   实数加法    合计     相对Goertzel\n');
fprintf('   Goertzel (M=8)          %7d    %7d   %7d     1.00\n', gM, gA, gM+gA);
fprintf('   定义式 DFT (M=8)        %7d    %7d   %7d     %.2f\n', fM, fA, fM+fA, (fM+fA)/(gM+gA));
fprintf('   FFT 800点+加窗          %7d    %7d   %7d     %.2f\n', wM, wA, wM+wA, (wM+wA)/(gM+gA));
fprintf('   FFT 补零至1024点        %7d    %7d   %7d     %.2f\n', pM, pA, pM+pA, (pM+pA)/(gM+gA));

%% ---------- 9. 语音误检 (虚警) 检验: 五种判决准则 (图8 表6) ----------
NS = 2000;
gLv = zeros(1,NS); gHv = gLv; fLv = gLv; fHv = gLv;
for i = 1:NS
    v = synth_speech(0.1, fs);                        % 合成一段"类语音"
    v = v(1:nk);
    [~, st] = decode_dtmf(v, 0, nk, fs, -Inf, -Inf);  % 无门限, 只取判决量
    gLv(i) = st(3); gHv(i) = st(4); fLv(i) = st(5); fHv(i) = st(6);
end
faArgmax = 100;                                       % 取组内最大者: 必输出按键
faGroup  = mean(gLv > gammaG & gHv > gammaG)*100;
faFloor  = mean(fLv > gammaF & fHv > gammaF)*100;
faBoth   = mean(gLv > gammaG & gHv > gammaG & fLv > gammaF & fHv > gammaF)*100;
faHi     = mean(gLv > gammaG & gHv > gammaG & fLv > gammaF+6 & fHv > gammaF+6)*100;
fprintf('\n[表6 语音误检] 测试集 %d 段类语音:\n', NS);
fprintf('   仅取组内最大 bin (无门限)         虚警率 = %6.2f%%\n', faArgmax);
fprintf('   仅组内比 > %d dB                   虚警率 = %6.2f%%\n', gammaG, faGroup);
fprintf('   仅峰底比 > %d dB                   虚警率 = %6.2f%%\n', gammaF, faFloor);
fprintf('   双准则 (组内比>%d 且 峰底比>%d)    虚警率 = %6.2f%%\n', gammaG, gammaF, faBoth);
fprintf('   双准则 (峰底比提到 %d dB)          虚警率 = %6.2f%%\n', gammaF+6, faHi);
% 对照: 干净信号在峰底比 14 dB 下仍应 100% 判定
grHi = decode_dtmf(x, starts, nk, fs, gammaG, gammaF+6);
fprintf('   (对照) 干净信号在峰底比 %d dB 门限下判定率 = %.1f%%\n', gammaF+6, ...
        100*sum(grHi == DIAL)/numel(DIAL));

figure('Name','虚警率对比','Position',[80 80 820 420]);
fa = [faArgmax faGroup faFloor faBoth faHi];
hb = bar(1:5, fa, 0.6); hold on;
for k = 1:5
    text(k, fa(k)+2, sprintf('%.2f', fa(k)), 'HorizontalAlignment','center', 'FontSize', 8.5);
end
set(gca, 'XTick', 1:5, 'XTickLabel', ...
    {'无门限(取最大)','仅组内比>6dB','仅峰底比>8dB','双准则 6/8dB','双准则 6/14dB'}, 'FontSize', 8);
xlabel(sprintf('判决准则（同一测试集：%d 段类语音信号，每段 100 ms）', NS));
ylabel('DTMF 虚警率 / %'); ylim([0 116]); grid on;
title({'判决准则对「语音被误判为 DTMF」虚警率的抑制作用', ...
       '（同一条件下干净 DTMF 的判定率始终为 100%）'});
saveas(gcf, fullfile('figs','fig08_虚警率对比.png'));

fprintf('\n全部结果与图件已生成于 figs/ 目录。\n');

%% ---------- 局部函数 ----------
function y = awgn_keypower(x, starts, nk, snrdb, fs) %#ok<INUSD>
%AWGN_KEYPOWER 按"键音段"平均功率定义 SNR 叠加高斯白噪声 (静音不计入信号功率)
segs = [];
for i = 1:numel(starts), segs = [segs, x(starts(i)+1 : starts(i)+nk)]; end %#ok<AGROW>
sp   = mean(segs.^2);
y    = x + randn(size(x)) * sqrt(sp/10^(snrdb/10));
end

function v = synth_speech(dur, fs)
%SYNTH_SPEECH 合成类语音段: 变基频谐波列 + 共振峰包络 + 音节起伏 (用于虚警测试)
n = round(dur*fs); t = (0:n-1)/fs;
f0 = 90 + 170*rand;
f0v = f0 .* (1 + 0.10*sin(2*pi*(1.5+2.5*rand)*t));
ph = cumsum(2*pi*f0v/fs);
v = zeros(1, n);
for k = 1:25
    amp = exp(-0.055*k) * abs(sin(pi*(0.2+0.7*rand)*(0:n-1)/n*k));
    v = v + amp .* sin(k*ph + 2*pi*rand);
end
v = v .* (0.35 + 0.65*abs(sin(2*pi*(2+4*rand)*t + 1)));
v = v / (max(abs(v)) + eps) * 1.4;
end

function xh = interp50(xs, ys)
%INTERP50 在扫描曲线上线性插值求正确率 50% 对应的 SNR
xh = NaN;
for i = 1:numel(xs)-1
    if ys(i) < 50 && ys(i+1) >= 50
        xh = xs(i) + (50 - ys(i))*(xs(i+1)-xs(i))/(ys(i+1)-ys(i));
        return;
    end
end
end

function draw_system_diagram()
%DRAW_SYSTEM_DIAGRAM 绘制图1 系统总体框图 (发送端双音合成 + 接收端Goertzel检测与双门限判决)
XMAX = 130; YMAX = 60;
fig = figure('Name','系统框图','Color','w','Position',[80 80 1400 560]);
ax = axes('Parent',fig,'Position',[0 0 1 1],'XLim',[0 XMAX],'YLim',[0 YMAX],'Visible','off');
hold(ax,'on');
    function draw_box(x,y,w,h,txt,fsz)
        rectangle(ax,'Position',[x y w h],'EdgeColor',[0 0 0],'LineWidth',1.5,'FaceColor',[0.93 0.96 1]);
        text(ax,x+w/2,y+h/2,txt,'HorizontalAlignment','center','VerticalAlignment','middle', ...
            'Color',[0 0 0],'FontName','Microsoft YaHei','FontSize',fsz,'Interpreter','tex');
    end
    function draw_arrow(x1,y1,x2,y2)
        annotation('arrow',[x1/XMAX x2/XMAX],[y1/YMAX y2/YMAX],'Color',[0 0 0],'LineWidth',1.5);
    end
text(ax,34,55,'发送端（DTMF 信号生成）','HorizontalAlignment','center','FontSize',12,'FontWeight','bold','Color',[0 0 0]);
text(ax,100,55,'接收端（DFT / Goertzel 解码）','HorizontalAlignment','center','FontSize',12,'FontWeight','bold','Color',[0 0 0]);
draw_box(2,40,18,10,sprintf('拨号序列\n（数字 / * / #）'),9.5);
draw_arrow(20,45,24,45);
draw_box(24,40,20,10,sprintf('键→双音映射\n4×4 查表'),9.5);
draw_arrow(44,45,48,45);
draw_box(48,40,18,10,sprintf('正弦合成\n双音等幅叠加'),9.5);
draw_arrow(66,45,72,45);
text(ax,69,50.5,sprintf('信道\n加性高斯白噪声'),'HorizontalAlignment','center','FontSize',7,'Color',[0.3 0.3 0.3]);
draw_box(72,40,14,10,sprintf('分帧\n800 点/键'),9.5);
draw_arrow(86,45,90,45);
draw_box(90,40,16,10,sprintf('Goertzel 递推×8\n（4 低 + 4 高）'),8.5);
draw_arrow(106,45,110,45);
draw_box(110,40,18,10,sprintf('8 个检测量\n|X(f)|^2'),9.5);
draw_box(2,24,64,8,'激励参数：每键 100 ms（800 点）+ 键间 50 ms（400 点）静音；两音各加随机初相；fs = 8 kHz',8.5);
draw_box(72,24,56,9,'双门限判决：组内比 \gamma_g > 6 dB 且 峰底比 \gamma_f > 8 dB，不足则拒判 "?"',8.5);
draw_arrow(119,40,119,33);
draw_box(72,8,18,8,sprintf('反查键表\n输出号码'),9.5);
draw_arrow(84,24,81,16);
draw_box(96,8,32,8,'性能统计：按键级 / 序列级正确率、语音虚警率',8.5);
draw_arrow(110,24,112,16);
text(ax,65,3,'低频组 f_L = 697/770/852/941 Hz，高频组 f_H = 1209/1336/1477/1633 Hz；相邻特征频率最小间隔 73 Hz', ...
    'HorizontalAlignment','center','FontSize',9,'Color',[0.2 0.2 0.2]);
print(fig,'figs/fig01_系统框图.png','-dpng','-r200');
end
