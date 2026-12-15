# set wd '/Users/tannerfrank/Dropbox/Work/Devonian terr ecosystems/shrimp_description/ShrimpPhyloAnalysis/SisterGroupProbs'

library(ggplot2)

data <- read.csv("cairocaris_sisgroups_simple_v9.csv")

data_filtered <- data[data$Freq >= 0.01,]

barplot <- ggplot(data_filtered, aes(x=X, y=Freq)) + 
  geom_bar(stat = "identity", fill = "slateblue", colour="black") +
  #coord_flip() +
  #scale_x_reverse() +
  theme_classic(base_size = 56) +
  theme(panel.grid.major.y = element_line(color = "grey",
                                          linewidth = 1,
                                          linetype = 1),
        panel.grid.minor.y = element_line(color = "grey93",
                                         linewidth = 1,
                                         linetype = 1)) +
  scale_y_continuous("PP", breaks = c(1:7)[c(FALSE, TRUE)]/10, 
                     minor_breaks = c(1:7)[c(TRUE, FALSE)]/10,
                     limits = c(0,0.75), expand = c(0, 0)) +
  theme(axis.text.x = element_blank(), 
        axis.ticks = element_blank(),
        axis.title.x = element_blank())
  

barplot

