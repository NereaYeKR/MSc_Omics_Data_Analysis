title: Practical NGS processing and Analysis
author: Nerea Ye
Date: 05/03/2026 

1.Differential Expression (EdgeR)

cd /Users/nereaye/Desktop/tutorial #Go to the tutorial folder

docker run -it -v /Users/nereaye/Desktop/tutorial:/tutorial -w /tutorial ceciliaklein/teaching:uvic #Activate Docker from the terminal 

export PATH=$PATH:/tutorial/teaching-utils/ #To access scripts without indication the full path, add /teaching-utils folder to the PATH environment variable

cd analysis #Go to the analysis folder

edgeR.analysis.R --input_matrix ../quantifications/encode.mouse.gene.expected_count.idr_NA.tsv \
                 --metadata ../data/gene.quantifications.index.tsv \
                 --fields tissue \
                 --coefficient 3 \
                 --output brain_X_liver #Run a differential expression analysis with edgeR, comparing tissues using the third coefficient and save the results to brain_X_liver

awk '$NF<0.01 && $2<-10{print $1"\tover_brain_X_liver"}' edgeR.cpm1.n2.brain_X_liver.tsv > edgeR.0.01.over_brain_X_liver.txt #Genes overexpressed in the brain

awk '$NF<0.01 && $2>10 {print $1"\tover_liver_X_brain"}' edgeR.cpm1.n2.brain_X_liver.tsv > edgeR.0.01.over_liver_X_brain.txt #Genes overexpressed in the liver

wc -l edgeR.0.01.over*.txt #Count how many overexpressed genes there are in each stage

awk '$3=="gene"{ match($0, /gene_id "([^"]+).+gene_type "([^"]+)/, var); print var[1],var[2] }' OFS="\t" /tutorial/refs/gencode.vM4.gtf \
| join.py --file1 stdin \
          --file2 <(cat edgeR.0.01.over_brain_X_liver.txt edgeR.0.01.over_liver_X_brain.txt) \
| sed '1igene\tedgeR\tgene_type'> gene.edgeR.brain_liver.unique.tsv #Extract gene IDs and types from a GTF file, join them with edgeR results, and save as a TSV with headers.

cut -f1 gene.edgeR.brain_liver.unique.tsv \
| tail -n+2 \
| selectMatrixRows.sh - ../quantifications/encode.mouse.gene.TPM.idr_NA.tsv \
| ggheatmap.R --width 5 \
              --height 8 \
              --col_metadata /tutorial/data/gene.quantifications.index.tsv \
              --colSide_by tissue \
              --col_labels labExpId \
              --row_metadata gene.edgeR.brain_liver.unique.tsv \
              --merge_row_mdata_on gene \
              --rowSide_by edgeR,gene_type \
              --row_labels none \
              --log \
              --pseudocount 0.1 \
              --col_dendro \
              --row_dendro \
              --matrix_palette /tutorial/palettes/palDiverging.txt \
              --colSide_palette /tutorial/palettes/palTissue.txt \
              --output heatmap.brain_X_liver.pdf #Generate a heatmap of selected genes’ TPM values, annotated by tissue and edgeR results, and save it as heatmap.brain_X_liver.pdf.


2. Gene Ontology Enrichment

awk '{split($10,a,/\"|\./); print a[2]}' /tutorial/refs/gencode.vM4.gtf | sort -u > universe.txt #Extract all unique gene IDs from the GTF file and save them to universe.txt

awk '{split($1,a,"."); print a[1]}' edgeR.0.01.over_brain_X_liver.txt \
| GO_enrichment.R --universe universe.txt \
                  --genes stdin \
                  --categ BP \
                  --output edgeR.over_brain_X_liver \
                  --species mouse #Perform Gene Ontology (BP) enrichment for genes overexpressed in brain vs liver using universe.txt as background, and save results to edgeR.over_brain_X_liver.

awk 'NR==1{$1="% "$1}{print $1,$2}' edgeR.over_brain_X_liver.BP.tsv #Add a % prefix to the first column header of the GO enrichment file and print the modified table.

wc -l edgeR.over_brain_X_liver.BP.tsv #Count the number of lines in edgeR.over_brain_X_liver.BP.tsv.

# Here is your data from Revigo. Scroll down for plot configuration options.

revigo.names <- c("term_ID","description","frequency","plot_X","plot_Y","log_size","value","uniqueness","dispensability");
revigo.data <- rbind(c("GO:0001764","neuron migration",0.06011338587183829,-6.168141497560244,2.532610687168039,4.325823419002744,-9.698970004336019,0.4505924033615727,0.62659867),
c("GO:0003329","pancreatic PP cell fate commitment",0.00044572596495128983,-5.806184674745226,1.0026281397062937,2.1986570869544226,-4.698970004336019,0.5444719804373152,0.5834975),
c("GO:0006355","regulation of DNA-templated transcription",11.206149791860168,3.4112625949191457,5.642906889530043,6.596288251937064,-13.045757490560675,0.7855535567522235,0.59264895),
c("GO:0007224","smoothened signaling pathway",0.05752420064868175,4.577769606491432,3.992258037890469,4.306703744429641,-3.5228787452803374,0.911627732516011,0.1421994),
c("GO:0007275","multicellular organism development",3.231010739554199,-5.711532121554628,3.0877414215907084,6.0561705017311125,-9.301029995663981,0.4354341220340404,0.66740616),
c("GO:0007417","central nervous system development",0.41952749868014017,-5.799807230744575,2.5919550527919895,5.169595090200985,-15.045757490560675,0.4148381906438618,0.52253259),
c("GO:0007492","endoderm development",0.02892108538190312,-6.092146019221855,4.611103069857717,4.0080889362915775,-3.5228787452803374,0.5749156432141064,0.63934119),
c("GO:0007548","sex differentiation",0.0907208484714552,-5.4371748056372455,4.743210168356278,4.504552412486566,-3.6989700043360187,0.576926624228351,0.43366624),
c("GO:0007610","behavior",0.18495356330370494,-6.0115265312286645,-1.0060789392740224,4.813901087703305,-5.045757490560675,0.6251802981641533,-0),
c("GO:0008152","metabolic process",54.415440901336254,4.900599965889255,-1.061229725405051,7.282553893608798,-6.3979400086720375,0.9963388695689884,0.01252768),
c("GO:0009059","macromolecule biosynthetic process",16.724416096146896,-2.2088788654523164,-5.751355677553718,6.7701827563470465,-8.221848749616356,0.9826804788757152,0.45235764),
c("GO:0009790","embryo development",0.4551742198007031,-6.102674183745913,3.027888618603643,5.2050120838068485,-3.3979400086720375,0.4691081763034137,0.67357388),
c("GO:0009953","dorsal/ventral pattern formation",0.04128785164513763,-6.777554085832443,2.877059677948725,4.162683865877892,-4.154901959985743,0.5131210044352926,0.6747794),
c("GO:0010629","negative regulation of gene expression",1.2908876919332912,3.0456614454950164,6.392894117532066,5.65772113369583,-4.698970004336019,0.8018182755332658,0.39391324),
c("GO:0019222","regulation of metabolic process",15.045562278478453,3.510220788012861,5.143684109950221,6.724240223213464,-7.3979400086720375,0.8374333392388397,0.3214135),
c("GO:0019827","stem cell population maintenance",0.04653719756357671,-4.690332159601947,3.170073664740244,4.214658438879918,-4.154901959985743,0.5808459564500941,0.41234011),
c("GO:0021510","spinal cord development",0.030317882673342827,-6.408665751142346,2.1530344607858463,4.0285712526925375,-4.221848749616356,0.4285290219947553,0.67668207),
c("GO:0021511","spinal cord patterning",0.004670186065890903,-6.825622230148597,2.1041839405224936,3.216429830876251,-5.221848749616356,0.45257894264538917,0.60628778),
c("GO:0021543","pallium development",0.03323639408716401,-5.6303613394470355,2.0688531876964222,4.068482713761754,-11.698970004336019,0.37311786414828635,0.59905939),
c("GO:0021780","glial cell fate specification",0.002637448544202218,-6.410514241204516,1.3994264065198156,2.9684829485539352,-6.045757490560675,0.4930415992818726,0.58057992),
c("GO:0030855","epithelial cell differentiation",0.24466380849386757,-5.955712297852504,3.8067967657319186,4.935406489752349,-5,0.4926549654649949,0.56763656),
c("GO:0032501","multicellular organismal process",4.906531549051603,3.569903250549453,-3.2692297598757256,6.237606565554471,-9.301029995663981,1,-0),
c("GO:0032502","developmental process",5.219655458939327,3.609178049967097,-1.706804219501445,6.26447379163993,-10.397940008672037,1,-0),
c("GO:0032989","cellular anatomical entity morphogenesis",0.12032613740465296,1.7389777130564,-4.674532729708425,4.627201940953156,-4.698970004336019,0.972751434003925,-0),
c("GO:0034654","nucleobase-containing compound biosynthetic process",10.903093042938798,-2.86574493952188,-5.83090835285405,6.584381549848584,-11,0.979621354303601,0.00520285),
c("GO:0035881","amacrine cell differentiation",0.0023251564668478114,-5.255077915555415,1.780914734111513,2.9138138523837167,-5,0.4307730722021512,0.66688227),
c("GO:0045165","cell fate commitment",0.21796283588006574,-6.3025927918527,3.9390223308192347,4.885219825115106,-6.301029995663981,0.5187228637881085,0.46526369),
c("GO:0045665","negative regulation of neuron differentiation",0.01493040031642569,1.6643094743677536,8.148148812116903,3.7209857441537393,-6.096910013008056,0.8099671748595126,0.66679515),
c("GO:0045685","regulation of glial cell differentiation",0.013630129667077339,1.254905663078136,8.509863595479711,3.6814221557210085,-4.698970004336019,0.845454139835233,0.6628994),
c("GO:0045944","positive regulation of transcription by RNA polymerase II",1.2668809482413925,3.507894962790777,5.96061974429577,5.649568496921975,-10.397940008672037,0.7824909580267618,0.18194239),
c("GO:0048663","neuron fate commitment",0.03332724269148529,-6.016688720178541,1.8556229500256578,4.069668096911595,-4,0.447419507019817,0.66005773),
c("GO:0048664","neuron fate determination",0.002691389903017979,-6.087088419776063,1.3338607388581354,2.977266212427293,-7,0.5004381269586733,0.36190037),
c("GO:0048863","stem cell differentiation",0.10150060317795231,-5.29856726750572,4.189910497544701,4.553312488900241,-3.6989700043360187,0.5398440534502298,0.52928309),
c("GO:0048870","cell motility",1.020167368112526,0.27222568085842314,-5.082562323935991,5.555504354876863,-4.096910013008056,0.9977091647068711,0.00312933),
c("GO:0050767","regulation of neurogenesis",0.12372444301004594,1.9575990037765323,7.794478078734056,4.639297191249825,-11.096910013008056,0.8020550877205366,-0),
c("GO:0050789","regulation of biological process",27.183753453240623,3.7320869373039045,5.194680309715012,6.981141186561688,-4.698970004336019,0.8370176372735807,0.56386496),
c("GO:0060235","lens induction in camera-type eye",0.0008602227221671389,-4.730066695029105,1.4609794245775598,2.482873583608754,-3.3979400086720375,0.5473067567015598,0.63069788),
c("GO:0060322","head development",0.2734968842903344,-5.784967319627688,4.1721216020276435,4.983788609863073,-27.522878745280337,0.5259741632413933,0),
c("GO:0070593","dendrite self-avoidance",0.023430422858235638,-5.325435054363766,2.4308090923874897,3.9166644645413973,-4.698970004336019,0.47503190787668853,0.58391864),
c("GO:0072091","regulation of stem cell proliferation",0.020151356046014365,4.43038688974961,2.2676950329481604,3.8511971761741606,-4.522878745280337,0.9045562916104123,0.63619195),
c("GO:0090304","nucleic acid metabolic process",14.335120514648258,-2.6160046082046424,-5.8067693591036935,6.703233152955511,-8.301029995663981,0.9796733395444491,0.64266787),
c("GO:0090596","sensory organ morphogenesis",0.12779275707230833,-5.132849571142482,3.6564648388242222,4.653347606600808,-7.154901959985743,0.453605484469589,0.47309475),
c("GO:0098700","neurotransmitter loading into synaptic vesicle",0.01321279389097645,1.8918880988154199,-3.1370184222416118,3.6679196853173615,-3.3979400086720375,0.9983556784316542,0.00226046),
c("GO:2000177","regulation of neural precursor cell proliferation",0.03761700022678083,4.330926772778484,2.5898378315979773,4.122248653978054,-5.221848749616356,0.9003518025115483,0.13805689));

one.data <- data.frame(revigo.data);
names(one.data) <- revigo.names;
one.data <- one.data [(one.data$plot_X != "null" & one.data$plot_Y != "null"), ];
one.data$plot_X <- as.numeric( as.character(one.data$plot_X) );
one.data$plot_Y <- as.numeric( as.character(one.data$plot_Y) );
one.data$log_size <- as.numeric( as.character(one.data$log_size) );
one.data$value <- as.numeric( as.character(one.data$value) );
one.data$frequency <- as.numeric( as.character(one.data$frequency) );
one.data$uniqueness <- as.numeric( as.character(one.data$uniqueness) );
one.data$dispensability <- as.numeric( as.character(one.data$dispensability) );
#head(one.data);

# --------------------------------------------------------------------------
# Names of the axes, sizes of the numbers and letters, names of the columns,
# etc. can be changed below

p1 <- ggplot( data = one.data );
p1 <- p1 + geom_point( aes( plot_X, plot_Y, colour = value, size = log_size), alpha = I(0.6) );
p1 <- p1 + scale_colour_gradientn( colours = c("blue", "green", "yellow", "red"), limits = c( min(one.data$value), 0) );
p1 <- p1 + geom_point( aes(plot_X, plot_Y, size = log_size), shape = 21, fill = "transparent", colour = I (alpha ("black", 0.6) ));
p1 <- p1 + scale_size( range=c(5, 30)) + theme_bw(); # + scale_fill_gradientn(colours = heat_hcl(7), limits = c(-300, 0) );
ex <- one.data [ one.data$dispensability < 0.15, ];
p1 <- p1 + geom_text( data = ex, aes(plot_X, plot_Y, label = description), colour = I(alpha("black", 0.85)), size = 3 );
p1 <- p1 + labs (y = "semantic space x", x = "semantic space y");
p1 <- p1 + theme(legend.key = element_blank()) ;
one.x_range = max(one.data$plot_X) - min(one.data$plot_X);
one.y_range = max(one.data$plot_Y) - min(one.data$plot_Y);
p1 <- p1 + xlim(min(one.data$plot_X)-one.x_range/10,max(one.data$plot_X)+one.x_range/10);
p1 <- p1 + ylim(min(one.data$plot_Y)-one.y_range/10,max(one.data$plot_Y)+one.y_range/10);


# --------------------------------------------------------------------------
# Output the plot to screen
p1 #Scatterplot REVIGO 

awk '{split($1,a,"."); print a[1]}' edgeR.0.01.over_liver_X_brain.txt \
| GO_enrichment.R --universe universe.txt \
                  --genes stdin \
                  --categ BP \
                  --output edgeR.over_liver_X_brain \
                  --species mouse #Perform Gene Ontology (BP) enrichment for genes overexpressed in liver vs brain using universe.txt as background, saving results to edgeR.over_liver_X_brain.

awk 'NR==1{$1="% "$1}{print $1,$2}' edgeR.over_liver_X_brain.BP.tsv #Add a % prefix to the first column header of the liver vs brain GO enrichment file and print the modified table.

wc -l edgeR.over_liver_X_brain.BP.tsv #Count the number of lines in edgeR.over_liver_X_brain.BP.tsv.

# Here is your data from Revigo. Scroll down for plot configuration options.

revigo.names <- c("term_ID","description","frequency","plot_X","plot_Y","log_size","value","uniqueness","dispensability");
revigo.data <- rbind(c("GO:0002250","adaptive immune response",0.19727774428366388,0.2277067412032181,6.031170084667028,4.841916061893772,-3.5228787452803374,0.9237025845067535,0.69740695),
c("GO:0002719","negative regulation of cytokine production involved in immune response",0.004917180708889388,6.695541173134862,-1.168119230674482,3.238798562713917,-3.6989700043360187,0.7894011199848581,0.63177088),
c("GO:0002790","peptide secretion",0.024429757505769742,-5.853121660427387,3.9608914548699636,3.9348013417465366,-3.3979400086720375,0.974470046690351,0.17526606),
c("GO:0003331","positive regulation of extracellular matrix constituent secretion",0.000635940230248974,5.308122954229677,4.448750533623344,2.3521825181113627,-4.154901959985743,0.8240196161305455,0.64721251),
c("GO:0006082","organic acid metabolic process",8.208083390842393,-3.357626704657522,-5.262885618470776,6.461073628817419,-4,0.9219124594411225,0.32444038),
c("GO:0006548","L-histidine catabolic process",0.046080115523085254,-2.562587164641692,-5.780852252778409,4.21037203402529,-3.6989700043360187,0.9312713126051784,0.2927221),
c("GO:0006631","fatty acid metabolic process",1.9280373442272922,-1.6266347938674377,-5.950895352992612,5.8319477995638485,-7,0.8669596932628563,0.51410415),
c("GO:0006638","neutral lipid metabolic process",0.2240241411996263,-0.05329820993265423,-6.8337183008255264,4.897132043382094,-8.301029995663981,0.9285207479646079,0.39451469),
c("GO:0006810","transport",19.13209716394505,-6.103467772624283,2.6437257486055317,6.828594360806262,-3.3979400086720375,0.9591685554411905,0.32169296),
c("GO:0006950","response to stress",7.723054048446608,-0.523471303976565,6.333623214161718,6.4346209523861795,-4.3979400086720375,0.937404459632239,0.4257694),
c("GO:0006953","acute-phase response",0.017357761463134943,0.3339439004853678,7.207664212615587,3.7863964613723042,-7.3979400086720375,0.9480092227706101,-0),
c("GO:0006954","inflammatory response",0.27152660518411664,0.024419484670855682,6.962168013078501,4.980648649207456,-4.522878745280337,0.9387472104745046,0.55785857),
c("GO:0006958","complement activation, classical pathway",0.0218405722826132,3.018366908612938,4.14671033717112,3.8861521819707967,-6.522878745280337,0.7227290169127774,0.4179192),
c("GO:0006959","humoral immune response",0.0929324441829014,0.4365157117809688,6.061530137999379,4.5150123452580155,-5.221848749616356,0.9271374725656708,0.59780523),
c("GO:0007548","sex differentiation",0.0907208484714552,-3.8761585442902997,5.030428029561792,4.504552412486566,-3.3979400086720375,0.981948244213074,0.32405489),
c("GO:0008152","metabolic process",54.415440901336254,4.598592011533088,6.935733754937258,7.282553893608798,-5,0.9963218069363036,0.00465388),
c("GO:0008202","steroid metabolic process",0.5310952628244445,-0.17049457272431856,-6.61881897462413,5.272006467798588,-6.154901959985743,0.923139978208291,0.56240993),
c("GO:0008203","cholesterol metabolic process",0.16367511676032967,-1.2197804306267166,-6.102635850261311,4.760821910929019,-3.6989700043360187,0.9075398809750445,0.41279769),
c("GO:0008406","gonad development",0.05877336895809938,2.827104094014994,-5.741547522750454,4.3160332821256615,-3.3010299956639813,0.9096614007850219,0.6914472),
c("GO:0009056","catabolic process",9.349880006027805,-6.217637222618786,-3.659164231682469,6.517637887708973,-5,0.968166256124499,0.0592409),
c("GO:0009058","biosynthetic process",28.283123770207997,-5.397171061133778,-4.361888154052917,6.998359136200294,-4.301029995663981,0.9612152746303713,0.15271908),
c("GO:0009605","response to external stimulus",2.014102201727282,-0.6649414682523781,6.7531455201841455,5.850913834934901,-6.096910013008056,0.9442145655957971,0.21912069),
c("GO:0009892","negative regulation of metabolic process",3.1693869956355196,5.676828244798344,-0.5813774258754355,6.047807379211614,-3.3010299956639813,0.7498301977046617,0.69044727),
c("GO:0010038","response to metal ion",0.24729273998141463,-1.3143292960632893,6.6206618174944065,4.940048070933549,-4,0.9439827704159639,0.54292981),
c("GO:0010466","negative regulation of peptidase activity",9.368762320632206E-05,6.522109905848349,-3.044720333704829,1.5314789170422551,-10.397940008672037,0.796499892767357,0.25390774),
c("GO:0010876","lipid localization",0.9081056146822246,-5.892221606840183,2.973163553696098,5.504969437154554,-4.698970004336019,0.9521061809458259,0.47588922),
c("GO:0010884","positive regulation of lipid storage",0.015262565525975377,5.048878346585609,3.7532758547526157,3.730540036477119,-3.6989700043360187,0.8105798552607861,0.56734229),
c("GO:0010898","positive regulation of triglyceride catabolic process",0.005666681694539965,6.317702107233985,3.4834354339474984,3.3003780648707024,-7.154901959985743,0.793945272810875,0.10668259),
c("GO:0010903","negative regulation of very-low-density lipoprotein particle remodeling",0.0019305328418272425,7.448035775247871,-0.8503245027241276,2.833147111912785,-4.698970004336019,0.813925845075988,0.60025828),
c("GO:0015918","sterol transport",0.09642159839261565,-5.5687360567984765,2.928053198336029,4.531018832208792,-7.301029995663981,0.9405730901046727,-0),
c("GO:0016042","lipid catabolic process",1.3324367333158524,-0.8043671390587186,-6.402245540552454,5.6714792409465655,-4.698970004336019,0.9116227293269673,0.62498746),
c("GO:0016053","organic acid biosynthetic process",4.191947656668135,-3.2861706032948543,-4.771416063896041,6.169247863814818,-4.522878745280337,0.9048012579356336,0.64455837),
c("GO:0016485","protein processing",0.4688469347510561,-5.826711039896803,-1.724693856363738,5.217865429342714,-4.154901959985743,0.9397567031548949,0.54392394),
c("GO:0019369","arachidonate metabolic process",0.04797941915717706,-1.5051539475597209,-6.215447340849479,4.227912401751748,-3.6989700043360187,0.9040325061799759,0.55831311),
c("GO:0019538","protein metabolic process",15.021811046486208,-4.924894808179299,-2.9526386022099103,6.723554095490983,-3.5228787452803374,0.9495518397934333,0.17564405),
c("GO:0022600","digestive system process",0.030996408186867403,3.4137516106632875,-6.665543738200868,4.0381828659906605,-4,0.9258654290811882,0.57080811),
c("GO:0030162","regulation of proteolysis",0.21893945837651954,4.649389129132619,-1.6552847710968415,4.887161389446413,-5.698970004336019,0.8246938380120483,0.44095241),
c("GO:0030212","hyaluronan metabolic process",0.028935280476328318,-7.106888066155016,-0.4257295631427398,4.008302024212002,-5.221848749616356,0.976451796303341,0.09206032),
c("GO:0031100","animal organ regeneration",0.0034749591152890367,-4.1549841144517465,5.485901104564855,3.0881360887005513,-3.6989700043360187,0.9859788885615455,-0),
c("GO:0031639","plasminogen activation",0.005473628410357241,-6.176654963216314,-1.518729581825163,3.2853322276438846,-10,0.9547899093570628,0.05022119),
c("GO:0033700","phospholipid efflux",0.009178548055334522,-5.3376732258093735,3.114495411766808,3.509740015570382,-4.698970004336019,0.9523863139331515,0.57377855),
c("GO:0034116","positive regulation of heterotypic cell-cell adhesion",0.018916382831021934,5.913453803985713,3.986919124762749,3.8237349883987313,-4.698970004336019,0.8366342107626078,0.31195124),
c("GO:0034368","protein-lipid complex remodeling",0.011163022255977526,3.4731811484235977,7.39847652700018,3.5947239464097467,-7.3979400086720375,0.9012596361703078,0.00219853),
c("GO:0034384","high-density lipoprotein particle clearance",0.0016182407644728355,3.661306985442219,-6.154321189864398,2.756636108245848,-5.221848749616356,0.8054552741402989,0.09965838),
c("GO:0040008","regulation of growth",0.24820690406239754,2.948415635416541,0.07132353511862974,4.941650543596003,-3.3979400086720375,0.8692149054751904,0.18263286),
c("GO:0042592","homeostatic process",2.0952811077261173,-3.05636291619589,1.0929631383126668,5.868074604162045,-3.5228787452803374,1,-0),
c("GO:0043152","induction of bacterial agglutination",0.00039178460613552865,0.950956445134674,6.555812311025654,2.143014800254095,-4.154901959985743,0.9306745963273616,0.66808979),
c("GO:0043434","response to peptide hormone",0.1511266532884526,-1.4179073337583155,6.33530927914932,4.726180941970846,-6.045757490560675,0.9458919814417674,0.26471717),
c("GO:0044238","primary metabolic process",45.860122788702384,-4.949534832851183,-4.264256612394787,7.208266958642596,-4,0.9576095980496825,0.27162302),
c("GO:0046464","acylglycerol catabolic process",0.09163785157132313,-0.6498744999912613,-6.754741885653234,4.508920071861401,-10,0.9293312420963634,-0),
c("GO:0046486","glycerolipid metabolic process",1.3570368319547248,-0.37231035913653454,-6.4590265356958785,5.679424262333466,-5,0.9163928425136285,0.6263736),
c("GO:0048585","negative regulation of response to stimulus",1.0093137989150178,5.8535158836823475,-0.037125086227875546,5.550859150931734,-5.698970004336019,0.7385568430875888,0.5463703),
c("GO:0050708","regulation of protein secretion",0.06561540447104593,4.419704822227913,2.808804951736427,4.363856319295069,-4.3979400086720375,0.8296477086224214,0.62318446),
c("GO:0050819","negative regulation of coagulation",0.0374949224147241,6.797034784839832,-1.0251157166731002,4.120837060254737,-17.397940008672037,0.7643194952035931,0.34964515),
c("GO:0050878","regulation of body fluid levels",0.15158089631005903,3.2837898101123253,-2.4204006599287466,4.7274843233086,-11.397940008672037,0.8162566578538621,0.45332262),
c("GO:0051179","localization",20.31279969393105,-2.1390090467978284,2.4842930139767434,6.854601565181338,-4.522878745280337,1,-0),
c("GO:0051180","vitamin transport",0.15284993775167194,-6.505388526536192,2.2994647040191554,4.731105051215921,-5.154901959985743,0.9710944893384436,0.19920004),
c("GO:0051235","maintenance of location",0.0966174906956834,-6.114219698746408,1.7725843899491642,4.531900233727593,-4.154901959985743,0.9729482077401072,0.18293481),
c("GO:0051239","regulation of multicellular organismal process",1.242615853830955,3.963841989336715,0.2124133540191612,5.641169601020967,-4.045757490560675,0.8532462020222928,0.15973014),
c("GO:0051336","regulation of hydrolase activity",0.0014791288391058726,5.57353174929867,-5.808217242666936,2.717670503002262,-8.154901959985743,0.8685521399149649,0.64651664),
c("GO:0055088","lipid homeostasis",0.192116407950661,-2.525582053302898,-0.7750977206907976,4.830402594264953,-11,0.9800416557480439,-0),
c("GO:0061045","negative regulation of wound healing",0.037986072681836035,6.4774809430718685,0.13072945241676853,4.126488570700374,-16.096910013008056,0.7453244021374114,0.35246422),
c("GO:0065009","regulation of molecular function",0.0335685592967137,1.061832954130201,-1.3841127003716103,4.072801149409849,-3.5228787452803374,0.8895111642879392,0.1126394),
c("GO:0070328","triglyceride homeostasis",0.016136983342567714,-2.309076419686075,-0.9462135613863741,3.7547304690237535,-9.698970004336019,0.9768525518547062,0.53980752),
c("GO:0070374","positive regulation of ERK1 and ERK2 cascade",0.06586523813292945,6.0021556813325025,2.367356059548977,4.365506704077209,-3.5228787452803374,0.7709047607629222,0.5715957),
c("GO:0070613","regulation of protein processing",0.012011888902604505,5.6720039654935475,-3.5413142657576646,3.6265456590271294,-3.3979400086720375,0.8413586478389433,0.58221187),
c("GO:0072376","protein activation cascade",0.020622633180931015,-5.733410148489834,-1.4485665408567208,3.86123561863404,-7,0.9510948289694505,0.41164487),
c("GO:0097006","regulation of plasma lipoprotein particle levels",0.020182585253749805,1.0451635560815404,0.7752431326544644,3.851869600729766,-8,0.8881790144588302,0.11488988),
c("GO:0097746","blood vessel diameter maintenance",0.09133407655062385,3.675487211275681,-4.139149151685753,4.507478060030504,-4.698970004336019,0.7609403242487971,0.48707456),
c("GO:1900047","negative regulation of hemostasis",0.03345215952242706,5.985984491503118,-1.7526364409685757,4.071292733834574,-17.69897000433602,0.7362471481562465,0),
c("GO:1901700","response to oxygen-containing compound",1.13737342376252,-1.0193724468023033,6.32733820835937,5.6027358787727035,-4.045757490560675,0.9373552292810519,0.51855993),
c("GO:1902042","negative regulation of extrinsic apoptotic signaling pathway via death domain receptors",0.012043118110339944,6.794586736045957,0.09400227472562138,3.6276730317666157,-3.5228787452803374,0.7788178029097609,0.60690068),
c("GO:1903034","regulation of response to wounding",0.06837209180841983,6.209927950361444,1.5225195902527784,4.38172861853511,-12,0.8028767483364981,0.6465355),
c("GO:1905952","regulation of lipid localization",0.05597977437521995,4.14728801575163,3.0082686136042396,4.2948848870000305,-6.522878745280337,0.8432527511580149,0.12245616),
c("GO:2000352","negative regulation of endothelial cell apoptotic process",0.00590232026199829,7.193093328695781,-1.5740932023535654,3.3180633349627615,-3.5228787452803374,0.8364064434505682,0.31320599));

one.data <- data.frame(revigo.data);
names(one.data) <- revigo.names;
one.data <- one.data [(one.data$plot_X != "null" & one.data$plot_Y != "null"), ];
one.data$plot_X <- as.numeric( as.character(one.data$plot_X) );
one.data$plot_Y <- as.numeric( as.character(one.data$plot_Y) );
one.data$log_size <- as.numeric( as.character(one.data$log_size) );
one.data$value <- as.numeric( as.character(one.data$value) );
one.data$frequency <- as.numeric( as.character(one.data$frequency) );
one.data$uniqueness <- as.numeric( as.character(one.data$uniqueness) );
one.data$dispensability <- as.numeric( as.character(one.data$dispensability) );
#head(one.data);


# --------------------------------------------------------------------------
# Names of the axes, sizes of the numbers and letters, names of the columns,
# etc. can be changed below

p2 <- ggplot( data = one.data );
p2 <- p2 + geom_point( aes( plot_X, plot_Y, colour = value, size = log_size), alpha = I(0.6) );
p2 <- p2 + scale_colour_gradientn( colours = c("blue", "green", "yellow", "red"), limits = c( min(one.data$value), 0) );
p2 <- p2 + geom_point( aes(plot_X, plot_Y, size = log_size), shape = 21, fill = "transparent", colour = I (alpha ("black", 0.6) ));
p2 <- p2 + scale_size( range=c(5, 30)) + theme_bw(); # + scale_fill_gradientn(colours = heat_hcl(7), limits = c(-300, 0) );
ex <- one.data [ one.data$dispensability < 0.15, ];
p2 <- p2 + geom_text( data = ex, aes(plot_X, plot_Y, label = description), colour = I(alpha("black", 0.85)), size = 3 );
p2 <- p2 + labs (y = "semantic space x", x = "semantic space y");
p2 <- p2 + theme(legend.key = element_blank()) ;
one.x_range = max(one.data$plot_X) - min(one.data$plot_X);
one.y_range = max(one.data$plot_Y) - min(one.data$plot_Y);
p2 <- p2 + xlim(min(one.data$plot_X)-one.x_range/10,max(one.data$plot_X)+one.x_range/10);
p2 <- p2 + ylim(min(one.data$plot_Y)-one.y_range/10,max(one.data$plot_Y)+one.y_range/10);


# --------------------------------------------------------------------------
# Output the plot to screen

p2 #Scatterplot REVIGO


3. Differential Splicing (SUPPA)

cd /tutorial/splicing #Go to splicing folder

suppa.py generateEvents -i exon-annot.gtf -e SE RI MX FL -o localEvents -f ioe #Generate alternative splicing events (SE, RI, MX, FL) from the GTF file and save them in IOE format as localEvents.

wc -l localEvents*.ioe #Count the number of lines in all localEvents*.ioe files.

events <- c("SE", "RI", "MX", "AF")
counts <- c(12253, 2762, 1053, 20127)
colors <- c("seagreen", "skyblue", "gold", "tomato") 
bar_positions <- barplot(counts,
                         names.arg = events,
                         col = colors,
                         ylim = c(0, 22000),
                         ylab = "Number of events",
                         xlab = "Event type (Brain vs Liver)")
text(x = bar_positions,
     y = counts / 2,
     labels = counts,
     col = "black",
     cex = 1.2) #Generate a plot of the events

# Compute PSI for all event types

event=SE; suppa.py psiPerEvent --total-filter 10 --ioe-file localEvents_${event}_strict.ioe --expression-file pc-tx.tsv -o PSI-${event}
event=RI; suppa.py psiPerEvent --total-filter 10 --ioe-file localEvents_${event}_strict.ioe --expression-file pc-tx.tsv -o PSI-${event}
event=MX; suppa.py psiPerEvent --total-filter 10 --ioe-file localEvents_${event}_strict.ioe --expression-file pc-tx.tsv -o PSI-${event}
event=AF; suppa.py psiPerEvent --total-filter 10 --ioe-file localEvents_${event}_strict.ioe --expression-file pc-tx.tsv -o PSI-${event}

# Split matrices into Brain and Liver only (según el enunciado)

event=SE; for tissue in Brain Liver; do selectMatrixColumns.sh PRNAembryo${tissue}1:PRNAembryo${tissue}2 PSI-${event}.psi > ${tissue}.${event}.psi; done
event=RI; for tissue in Brain Liver; do selectMatrixColumns.sh PRNAembryo${tissue}1:PRNAembryo${tissue}2 PSI-${event}.psi > ${tissue}.${event}.psi; done
event=MX; for tissue in Brain Liver; do selectMatrixColumns.sh PRNAembryo${tissue}1:PRNAembryo${tissue}2 PSI-${event}.psi > ${tissue}.${event}.psi; done
event=AF; for tissue in Brain Liver; do selectMatrixColumns.sh PRNAembryo${tissue}1:PRNAembryo${tissue}2 PSI-${event}.psi > ${tissue}.${event}.psi; done

event=SE; suppa.py diffSplice --method empirical \
--input localEvents_${event}_strict.ioe \
--psi Brain.${event}.psi Liver.${event}.psi \
--tpm expr.Brain.tsv expr.Liver.tsv \
-c -gc -o DS.${event}

event=RI; suppa.py diffSplice --method empirical \
--input localEvents_${event}_strict.ioe \
--psi Brain.${event}.psi Liver.${event}.psi \
--tpm expr.Brain.tsv expr.Liver.tsv \
-c -gc -o DS.${event}

event=MX; suppa.py diffSplice --method empirical \
--input localEvents_${event}_strict.ioe \
--psi Brain.${event}.psi Liver.${event}.psi \
--tpm expr.Brain.tsv expr.Liver.tsv \
-c -gc -o DS.${event}

event=AF; suppa.py diffSplice --method empirical \
--input localEvents_${event}_strict.ioe \
--psi Brain.${event}.psi Liver.${event}.psi \
--tpm expr.Brain.tsv expr.Liver.tsv \
-c -gc -o DS.${event} #Perform differential splicing analysis with SUPPA for SE, RI, MX, and AF events between brain and liver, saving results to DS.<event> files.

# Distribution of ΔPSI
awk 'NR>1 {print $2}' DS.SE.dpsi | sort -n | head -n 5

# Statistically significant events
awk 'NR>1 && $3 < 0.05' DS.SE.dpsi | wc -l

# Evaluation of ΔPSI magnitude
awk 'NR>1 && ($2 > 0.5 || $2 < -0.5) && $3 < 0.05' DS.SE.dpsi | wc -l

# SE – Exon Skipping
event=SE
awk 'BEGIN{FS=OFS="\t"} NR==1{print} \
NR>1 && $2!="nan" && ($2>0.3 || $2<-0.3) && $3<0.05{print}' \
DS.${event}.dpsi > top.${event}.dpsi

# RI – Intron Retention
event=RI
awk 'BEGIN{FS=OFS="\t"} NR==1{print} \
NR>1 && $2!="nan" && ($2>0.2 || $2<-0.2) && $3<0.05{print}' \
DS.${event}.dpsi > top.${event}.dpsi

# MX – Mutually Exclusive Exon
event=MX
awk 'BEGIN{FS=OFS="\t"} NR==1{print} \
NR>1 && $2!="nan" && ($2>0.2 || $2<-0.2) && $3<0.05{print}' \
DS.${event}.dpsi > top.${event}.dpsi

# AF – Alternative First Exon
event=AF
awk 'BEGIN{FS=OFS="\t"} NR==1{print} \
NR>1 && $2!="nan" && ($2>0.3 || $2<-0.3) && $3<0.05{print}' \
DS.${event}.dpsi > top.${event}.dpsi

# Count the number of significant events.
wc -l top.*.dpsi

events <- c("SE", "RI", "MX", "AF")
counts <- c(57, 18, 9, 55)  
colors <- c("seagreen", "skyblue", "gold", "tomato")
bar_positions <- barplot(counts,
                         names.arg = events,
                         col = colors,
                         ylim = c(0, max(counts) + 10),
                         ylab = "Number of significant events",
                         xlab = "Event type (Brain vs Liver)")
text(x = bar_positions,
     y = counts / 2,
     labels = counts,
     col = "black",
     cex = 1.2) #Plot of the events

for event in SE RI MX AF; do
    echo "Processing heatmap for ${event}..."

    tail -n+2 top.${event}.dpsi | cut -f1 > top.${event}.ids

    head -1 DS.${event}.psivec > top.${event}.psivec
    grep -Ff top.${event}.ids DS.${event}.psivec >> top.${event}.psivec

    sed -i '1s/.*/PRNAembryoBrain1\tPRNAembryoBrain2\tPRNAembryoLiver1\tPRNAembryoLiver2/' \
        top.${event}.psivec

    Rscript /tutorial/teaching-utils/ggheatmap.R \
        --input_matrix top.${event}.psivec \
        --width 5 \
        --height 8 \
        --col_metadata /tutorial/data/gene.quantifications.index.tsv \
        --colSide_by tissue \
        --col_labels labExpId \
        --row_labels none \
        --col_dendro \
        --row_dendro \
        --matrix_palette /tutorial/palettes/palDiverging.txt \
        --colSide_palette /tutorial/palettes/palTissue.txt \
        --output heatmap.DS.${event}.brain_X_liver.pdf

done #Generate the heatmaps of the events. 


4. H3K4me3 Peaks Analysis

cd /tutorial/results #Go to results folder.

ls #We see that there are CHIPembryoBrain.narrowPeak and CHIPembryoLiver.narrowPeak 

sort -k1,1 -k2,2n CHIPembryoBrain.narrowPeak > brain_peaks_sorted.bed
sort -k1,1 -k2,2n CHIPembryoLiver.narrowPeak > liver_peaks_sorted.bed #Sort brain and liver ChIP-seq peak files by chromosome and start position

bedtools intersect -a brain_peaks_sorted.bed -b liver_peaks_sorted.bed -u > shared_peaks.bed #Find ChIP-seq peaks shared between brain and liver and save them to shared_peaks.bed.

wc -l shared_peaks.bed #Count lines of shared_peaks.bed

bedtools intersect -a brain_peaks_sorted.bed -b liver_peaks_sorted.bed -v > exclusive_brain.bed

wc -l exclusive_brain.bed

bedtools intersect -a liver_peaks_sorted.bed -b brain_peaks_sorted.bed -v > exclusive_liver.bed

wc -l exclusive_liver.bed

counts <- c(18655, 4812, 7113)
categories <- c("Shared", "Brain-exclusive", "Liver-exclusive")
colors <- c("#006400", "#CCCC00", "#6B8E23")
bar_positions <- barplot(counts, 
                         names.arg = categories, 
                         col = colors, 
                         main = "H3K4me3 Peaks Comparison: Brain vs Liver",
                         ylab = "Number of Peaks",
                         las = 1)
text(x = bar_positions,
     y = counts / 2,   
     labels = counts,
     col = "black",
     cex = 1.2) #Generate a plot of H3K4me3 Peaks

5.TSS Integration

cd /tutorial/refs #Go to ref folder

awk 'BEGIN{FS=OFS="\t"}$7=="+" && $3=="gene" && $0~/gene_type "protein_coding"/{ 
    match($0, /gene_id "([^"]+)/, id); 
    print $1,$4-200,$4+200,id[1] 
}' /tutorial/refs/gencode.vM4.gtf > TSS_gene_positivestrand.bed #Extract +/- 200 bp regions around the TSS of protein-coding genes on the positive strand and save to TSS_gene_positivestrand.bed.

awk 'BEGIN{FS=OFS="\t"}$7=="-" && $3=="gene" && $0~/gene_type "protein_coding"/{ 
    match($0, /gene_id "([^"]+)/, id); 
    print $1,$5-200,$5+200,id[1] 
}' /tutorial/refs/gencode.vM4.gtf > TSS_gene_negativestrand.bed

# Merge genes TSS
cat TSS_gene_*.bed | bedtools sort > TSS_gene.bed

cd /tutorial/analysis #Go to analysis folder

# Extract gene IDs without version
cut -f1 edgeR.0.01.over_brain_X_liver.txt | sed 's/\..*//' > brain_deg_ids.txt
cut -f1 edgeR.0.01.over_liver_X_brain.txt | sed 's/\..*//' > liver_deg_ids.txt

# Filter TSS_gene.bed
grep -Ff brain_deg_ids.txt /tutorial/refs/TSS_gene.bed > degs_tss_brain_200.bed
grep -Ff liver_deg_ids.txt /tutorial/refs/TSS_gene.bed > degs_tss_liver_200.bed

# Combine both sets
cat degs_tss_brain_200.bed degs_tss_liver_200.bed | bedtools sort | uniq > degs_tss_200.bed

wc -l degs_tss_200.bed #count lines in degs_tss_200.bed

# TSS overlapping peaks

# Shared peaks
bedtools intersect -a degs_tss_200.bed -b ../results/shared_peaks.bed -u > final_tss_shared.bed
wc -l final_tss_shared.bed

# Brain-only peaks
bedtools intersect -a degs_tss_200.bed -b ../results/exclusive_brain.bed -u > final_tss_brain_only.bed
wc -l final_tss_brain_only.bed

# Liver-only peaks
bedtools intersect -a degs_tss_200.bed -b ../results/exclusive_liver.bed -u > final_tss_liver_only.bed
wc -l final_tss_liver_only.bed

counts_tss <- c(69, 17, 43) 
categories_tss <- c("Shared", "Brain-exclusive", "Liver-exclusive")
colors <- c("#006400", "#CCCC00", "#6B8E23")
bar_positions <- barplot(counts_tss, 
                         names.arg = categories_tss, 
                         col = colors, 
                         main = "H3K4me3 Marks at DEGs Promoters (TSS)",
                         ylab = "Number of Genes",
                         las = 1)
text(x = bar_positions,
     y = counts_tss / 2,   
     labels = counts_tss,
     col = "black",
     cex = 1.2) #Generate a plot of H3K4me3 Marks

#Add tracks to UCSC Browser

track autoScale=on name=RNAseq,brain,PRNAembryoBrain1 color=204,204,0 viewLimits=0:80 maxHeightPixels=30 type=bigWig visibility=2 bigDataUrl=https://public-docs.crg.es/rguigo/Data/cklein/courses/UVIC/UCSC/PRNAembryoBrain1.bw
track autoScale=on name=RNAseq,brain,PRNAembryoBrain2 color=204,204,0 viewLimits=0:80 maxHeightPixels=30 type=bigWig visibility=2 bigDataUrl=https://public-docs.crg.es/rguigo/Data/cklein/courses/UVIC/UCSC/PRNAembryoBrain2.bw
track autoScale=on name=RNAseq,heart,PRNAembryoHeart1 color=128,0,128 viewLimits=0:80 maxHeightPixels=30 type=bigWig visibility=2 bigDataUrl=https://public-docs.crg.es/rguigo/Data/cklein/courses/UVIC/UCSC/PRNAembryoHeart1.bw
track autoScale=on name=RNAseq,heart,PRNAembryoHeart2 color=128,0,128 viewLimits=0:80 maxHeightPixels=30 type=bigWig visibility=2 bigDataUrl=https://public-docs.crg.es/rguigo/Data/cklein/courses/UVIC/UCSC/PRNAembryoHeart2.bw
track autoScale=on name=RNAseq,liver,PRNAembryoLiver1 color=107,142,35 viewLimits=0:80 maxHeightPixels=30 type=bigWig visibility=2 bigDataUrl=https://public-docs.crg.es/rguigo/Data/cklein/courses/UVIC/UCSC/PRNAembryoLiver1.bw
track autoScale=on name=RNAseq,liver,PRNAembryoLiver2 color=107,142,35 viewLimits=0:80 maxHeightPixels=30 type=bigWig visibility=2 bigDataUrl=https://public-docs.crg.es/rguigo/Data/cklein/courses/UVIC/UCSC/PRNAembryoLiver2.bw

head -n1 final_tss_shared.bed # choose a gene of shared file

head -n1 final_tss_brain_only.bed # choose a gene of only brain file

tail -n1 final_tss_liver_only.bed # choose a gene of only liver file

6.Alternative First Exons

cd /tutorial/splicing #Go to splicing folder

cat top.AF.dpsi #See all the top.AF.dpsi to see the events with a ΔPSI near to 1 and -1

