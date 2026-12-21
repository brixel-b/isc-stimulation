
load('process_inj1p5_h.m')

inj1p5h_inj2p5 = table(t_inj2p5,s_inj2p5);
inj1p5h_inj2p5_bk = table(t_inj2p5,s_inj2p5_comp);
inj1p5h_inj2p5_ths = table(t_inj2p5,s_inj2p5_comp_ths);

writetable(inj1p5h_inj2p5,'Z:/Brixel/Research/Analysis/0 Hydrotesting_Jan&Mar2017/_python/postHS_cri/analytical fits/_comp/inj1p5/inj1p5h_inj2p5.txt','Delimiter','\t')
writetable(inj1p5h_inj2p5_bk,'Z:/Brixel/Research/Analysis/0 Hydrotesting_Jan&Mar2017/_python/postHS_cri/analytical fits/_comp bk/inj1p5/inj1p5h_inj2p5_bk.txt','Delimiter','\t')
writetable(inj1p5h_inj2p5_ths,'Z:/Brixel/Research/Analysis/0 Hydrotesting_Jan&Mar2017/_python/postHS_cri/analytical fits/_comp ths/inj1p5/inj1p5h_inj2p5_ths.txt','Delimiter','\t')
