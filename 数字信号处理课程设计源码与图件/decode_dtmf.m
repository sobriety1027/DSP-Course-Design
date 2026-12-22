function [seqOut, stat, Eall] = decode_dtmf(x, starts, nk, fs, gammaG, gammaF)
%DECODE_DTMF 用 Goertzel + 双门限准则解码 DTMF 信号（对应报告加分项要求的封装函数）
%   [seqOut, stat, Eall] = DECODE_DTMF(x, starts, nk, fs, gammaG, gammaF)
%
%   输入
%     x       : 含噪或干净的 DTMF 序列
%     starts  : 各键音段起始下标(0 基), 由 gen_dtmf 给出
%     nk      : 每键样点数
%     fs      : 采样率 Hz
%     gammaG  : 组内比门限 dB (推荐 6)   —— 抑制"组内选错频率"
%     gammaF  : 峰底比门限 dB (推荐 8)   —— 抑制"语音等宽带信号误判为 DTMF"
%
%   输出
%     seqOut : 判定出的按键字符串; 不满足门限的输出 '?' (表示拒判)
%     stat   : 每键诊断量矩阵 [iL iH gL gH fL fH]
%     Eall   : 每键 8 个特征频率上的检测量(dB)
%
%   判决准则(两组各自独立判决, 都通过才接受):
%     (1) 组内比   gL = 10*lg( Emax / Esecond ) > gammaG
%         —— 主峰必须明显高于同组其余 3 个频点, 否则说明没有干净的双音
%     (2) 峰底比   fL = 10*lg( Emax / median(E) ) > gammaF
%         —— 主峰必须明显高于本组噪声基底, 用以区分"语音段"这类无冲激的宽带能量
%     高频组同理。两组都判出后才查 4x4 表还原按键。

ROW = [697 770 852 941];
COL = [1209 1336 1477 1633];
KEYMAP = {'1','2','3','A'; '4','5','6','B'; '7','8','9','C'; '*','0','#','D'};

if nargin < 5, gammaG = 6; end
if nargin < 6, gammaF = 8; end

seqOut = '';
stat   = [];
Eall   = [];

for i = 1:numel(starts)
    seg = x(starts(i)+1 : starts(i)+nk);            % 取一个键音段 (N = nk 点)
    EL = zeros(1, 4); EH = zeros(1, 4);
    for k = 1:4
        EL(k) = goertzel_pow(seg, ROW(k), fs);       % 4 个低频组检测量
        EH(k) = goertzel_pow(seg, COL(k), fs);       % 4 个高频组检测量
    end
    EdB = 10*log10([EL, EH] / max([EL, EH], [], 'all') + realmin);
    Eall = [Eall; EdB];                              %#ok<AGROW>

    sL = sort(EL, 'descend');  sH = sort(EH, 'descend');
    [~, iL] = max(EL);         [~, iH] = max(EH);
    gL = 10*log10(sL(1) / max(sL(2), realmin));      % 组内比: 主峰/次峰
    gH = 10*log10(sH(1) / max(sH(2), realmin));
    fL = 10*log10(max(EL(iL), realmin) / max(median(EL), realmin));   % 峰底比: 主峰/噪声底
    fH = 10*log10(max(EH(iH), realmin) / max(median(EH), realmin));
    stat = [stat; iL iH gL gH fL fH];                %#ok<AGROW>

    if (gL > gammaG) && (gH > gammaG) && (fL > gammaF) && (fH > gammaF)
        ch = KEYMAP{iL, iH};                          % 反查 4x4 键表
    else
        ch = '?';                                     % 拒判, 避免输出错误号码
    end
    seqOut = [seqOut, ch];                            %#ok<AGROW>
end
