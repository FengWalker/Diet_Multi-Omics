###### 全局变量
global_colors <- list(  
  omic_colors = c(Transcriptome = "#4DBBD5FF", 
                  TransBTM ="#4DBBD5FF" , 
                  Metabolome = "#C7853AFF",
                  Metabolites = "#C7853AFF", 
                  Metabolic = "#C7853AFF", 
                  Species = "#3C5488FF",
                  Microbime = "#3C5488FF", 
                  Microbiome = "#3C5488FF", 
                  Phenome = "#F39B7FFF",
                  SNPs = "#55dd99FF"),  
  background_color = "#FFFFFF", 
  group_color = c(CD="#006400",MD="#0047A7",JD="#ff7f00",TJD="#ff7f00",SD = "#006400"),
  phenotype_colors = c(Anthropometrics="#EB6C63cc",
                       `Body composition`="#5D4B00cc",
                       `Cardiometabolic parameters`=	"#004B00cc",
                       CGM=	"#00595Dcc",
                       `Glucose metabolism`="#2B4B84cc",
                       `Inflammatory measures`=	"#C024B0cc" ),
 phen_colors =c(`2h-glucose`	 ="#4F6BA7",
                AIRI	 ="#89A4E7",
                `C-peptide_AUC`	 ="#739AEE",
                `Disposition index`	 ="#2F7AE4",
                `Fasting C-peptide`	 ="#0047A7",
                `Fasting glucose`	 ="#2D68C0",
                `Fasting insulin`	 ="#6085D2",
                Glucose_AUC	 ="#4271C4",
                HbA1c	 ="#71A5FF",
                HIRI	 ="#46619A",
                `HOMA-IR`	 ="#0040A5",
                Insulin_AUC	 ="#4775C8",
                `Insulinogenic index`	 ="#4970BC",
                `Matsuda index`	 ="#0045AA",
                MISI	 ="#00428E",
                BMI	 ="#8F2110",
                Waist	 ="#F28C86",
                Weight	 ="#BA716D",
                WHR	 ="#810800",
                CRP	 ="#DB69CD",
                `CV of glucose`	 ="#005E62",
                eA1c	 ="#00878B",
                HBGI	 ="#00A0A3",
                LBGI	 ="#00B3B7",
                MAGE	 ="#007E83",
                `Mean glucose`	 ="#007579",
                MODD	 ="#00A4A7",
                `SD of glucose`	 ="#007B7E",
                `TAR, >250mg/dl`	 ="#008488",
                `TAR, 181-250mg/dl`	 ="#009CA0",
                `TBR, <54mg/dl`	 ="#00575A",
                `TBR, 54-69 mg/dl`	 ="#006F72",
                `TIR, 70-180 mg/dl`	 ="#00AEB2",
                DBP	 ="#48AD64",
                `Fasting FFA`	 ="#00BC47",
                FFA_AUC	 ="#009039",
                HDL	 ="#007B00",
                LDL	 ="#2A8C48",
                SBP	 ="#78C68A",
                TC	 ="#6BC481",
                TG	 ="#7AC58B",
                SAT	 ="#796600",
                TAT	 ="#B39D00",
                VAT	 ="#B09C00",
                VFR	 ="#A09031") ,
 RNR = c("NR" = "#1E88E5", "R" = "#D81B60"),
 delta_stage = c(`T2-T1`= "#D81B60",`T3-T2`="#1E88E5",`T3-T1`="#228B22"),
  stage_color = c(T1= "#932689",T2="#1B549F",T3="#64B961"),
  grid_color = "#CCCCCC",  
  text_color = "#333333" ,
  ## 
  corelation_colors = c(Positive = "#FF4BCC", Negative = "#4169E1"),  
  sig_type_colors = c("UP" = "#E41A1C", "DOWN" = "#377EB8")  ,
  
  imp_bar_fill = "tan",
  imp_errbar   = "red" ,
 type_color = c(  
   # 代谢物和小分子 - 紫红色系  
   "Sphingomyelins" = "#8B4513",               # 深棕红色  
   "Vitamins and cofactors" = "#A0522D",       # 赭色  
   "Triglycerides" = "#CD853F",                # 秘鲁色  
   "Amino acids" = "#DEB887",                  # 实木色  
   "Amino acids related" = "#D2691E",          # 巧克力色  
   "Phosphatidylcholines" = "#BC8F8F",         # 玫瑰棕色  
   "Carboxylic Acids" = "#F4A460",             # 沙棕色  
   "Diglycerides" = "#DAA520",                 # 金菊色  
   "Hormones and related" = "#B8860B",         # 暗金色  
   "Ceramides" = "#D2B48C",                    # 茶色  
   "Cholesteryl esters" = "#9370DB",           # 中紫色  
   "Dihexosylceramides" = "#8B4513",           # 马鞍棕色  
   "Lysophosphatidylcholines" = "#A0522D",     # 赭色  
   "Trihexosylceramides" = "#6B4423",          # 深棕色  
   "Carbohydrates and related" = "#8B7355",    # 棕灰色  
   "Lipids" = "#CD853F",                       # 秘鲁色  
   "Small molecules" = "#DEB887",              # 实木色  
   
   # 细菌 - 绿色系  
   "Bacteroidetes" = "#228B22",                # 森林绿  
   "Firmicutes" = "#32CD32",                   # 酸橙绿  
   "Proteobacteria" = "#006400",               # 深绿色  
   "Actinobacteria" = "#3CB371",               # 中海绿  
   
   # 细胞功能和通路 - 蓝色系  
   "Cell Structure and Extracellular Interactions" = "#4682B4",  # 钢青色  
   "Innate immunity" = "#1E90FF",                               # 道奇蓝  
   "Adaptive immunity" = "#4169E1",                             # 皇家蓝  
   "Cell proliferation and bioenergetics" = "#6495ED",          # 矢车菊蓝  
   "Metabolism" = "#87CEEB",                                    # 天蓝色  
   "Immune response" = "#0000CD",                               # 中蓝色  
   "Cell signaling" = "#483D8B",                                # 暗灰蓝色  
   "Antiviral response" = "#00CED1",                           # 深青色  
   "Protein Synthesis and Degradation" = "#5F9EA0",             # 军校蓝  
   "Immunity pathway" = "#0000CD",                             # 中蓝色  
   "Other pathway" = "#4682B4"                                 # 钢青色  
 ) ,
 clust_colors = c("1" = "#1f78b4", "2" = "#33a02c", "3" = "#e31a1c", "4" = "#ff7f00", "5" = "#6a3d9a") 
 
)  
 

theme_cell <- function(...) {  
  theme_minimal(...) +  
    theme(  
      plot.title = element_text(color = global_colors$text_color,size = 8, hjust = 0.5, face = "bold"),
      plot.background = element_rect(fill = global_colors$background_color, color = NA),  
      panel.grid.major = element_line(color = global_colors$grid_color, size = 0.2),  
      panel.grid.minor = element_line(color = global_colors$grid_color, size = 0.1),  
      text = element_text(color = global_colors$text_color),  
      axis.text = element_text(color = global_colors$text_color),  
      axis.title = element_text(color = global_colors$text_color, face = "bold"),  
      legend.text = element_text(color = global_colors$text_color),  
      legend.title = element_text(color = global_colors$text_color, face = "bold") 
    )  
}


library(ggplot2)

theme_nature_medicine <- function(base_size = 7, base_family = "sans") {
  # Nature recommends sans-serif fonts (Helvetica/Arial)
  # Base size is typically small (around 7pt) for print
  
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      # -- Text --
      # Title: Bold, slightly larger, left-aligned (standard for Nature)
      plot.title = element_text(size = rel(1.2), face = "bold", hjust = 0, margin = margin(b = 10)),
      # Axis titles: standard size
      axis.title = element_text(size = rel(1), face = "plain"),
      # Axis text: slightly smaller
      axis.text = element_text(size = rel(0.9), color = "black"),
      
      # -- Lines and Borders --
      # Axis lines: solid black, thin
      axis.line = element_line(color = "black", linewidth = 0.5),
      # Ticks: solid black, thin, pointing out
      axis.ticks = element_line(color = "black", linewidth = 0.5),
      axis.ticks.length = unit(0.15, "cm"),
      
      # -- Background and Grid --
      # Background: strictly white
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      # Grid: Nature usually removes grids. If you strictly need them, comment these out.
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      
      # -- Legend --
      # Legend background: transparent
      legend.background = element_rect(fill = "transparent", color = NA),
      legend.key = element_rect(fill = "transparent", color = NA),
      # Text alignment
      legend.title = element_text(size = rel(1), face = "bold"),
      legend.text = element_text(size = rel(0.9)),
      
      # -- Strip (Facets) --
      # Background for facet labels: clean, no fill or light gray
      strip.background = element_rect(fill = NA, color = NA),
      strip.text = element_text(size = rel(1), face = "bold", color = "black")
    )
}
