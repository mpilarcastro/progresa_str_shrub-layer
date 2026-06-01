###24 noviembre 2025. Script para realizar análisis sencillos (ANOVAs, etc.) y figuras con C/ha, shannon, riqueza, etc.
###para los datos del estrato arbustivo.



#--------------------------------------
#     Read data
#--------------------------------------
arb <- read.csv("arbustos.csv", header=T,sep=";")
str(arb)

## forty: vegetation type
  #E0: managed eucalypt plantations
  #E10: recent abandoned plantation (c.a. 10 years ago)
  #E27: old abandonded plantations (>27 years ago)
  #Q: Q. suber forest
## Parcela_code: unique code asigned to each sample plot
## mean_height_cm_ mean shrub height of shrub layer (cm)
## height_m: the same as before/100
## cover: shrub cover %
## cover_ttx1: the same as befor/100
## richness: number of shrub species (all woody plants, including small trees)
## shannon: shrub diversity Shannnon index


#--------------------------------------
#     Load required libraries
#--------------------------------------

library(dplyr)
library(emmeans)
library(multcomp)
library(DHARMa)

#-----------------------------------------------------------------------------------------------------
#     Creates summary table with means and se and export it as "result_str_treelayer.csv"
#------------------------------------------------------------------------------------------------------

Tab <- arb %>%
  group_by(forty) %>%
  summarise(
    height = mean(height_m, na.rm = TRUE), 
    se_height = sd(height_m, na.rm = TRUE) / sqrt(n()),
    
    cover = mean(cover_ttx1, na.rm = TRUE),
    se_cover = sd(cover_ttx1, na.rm = TRUE) / sqrt(n()),
    
    mean_richness = mean(richness, na.rm = TRUE),
    se_richness = sd(richness, na.rm = TRUE) / sqrt(n()),
    
    mean_shannon = mean(shannon, na.rm = TRUE),
    se_shannon = sd(shannon, na.rm = TRUE) / sqrt(n()),
    )

write.table(Tab, file="str_shrub_results.csv", col.names= T, row.names = F, sep=";")
  
#-------------------------------------------
#         Statistical analysis
#-------------------------------------------

arb$forty<-as.factor(arb$forty)

## 1. Height 

# modelo lienal
m_height_m <- lm(height_m ~ forty, data=arb)
anova_m_height_m <- anova(m_height_m)

summary(mod_gls)

# Exploro residuos
plot(m_height_m, which = 1) #Exploro residuos vs fitted values. Tiene que dar una línea plana, sin patrón 
plot(m_height_m, which = 2) # QQ-Plot de residuos
plot(m_height_m, which = 4)  # Cook's distance (problemática si >1 o >4/n). Repetir el modelo sin ese punto

# Validar con DHARMa 
residuos_height_m <- simulateResiduals(fittedModel = m_height_m)
#plot(residuos_height_m)
testCategorical(residuos_height_m, catPred = arb$forty) #mejor para var indep categórica

# Veo resultados del modelo
anova_m_height_m

# Post-hoc (solo si es significativo)
mi_emmeans<-emmeans(m_height_m, pairwise ~ forty, adjust = "Tukey")
cld(mi_emmeans, Letters = letters, decreasing = FALSE) # Asignar letras de menor a mayor

## 2. Cover 

# modelo lineal
m_cover <- lm(cover ~ forty, data=arb)
anova_m_cover <- anova(m_cover)

# Exploro residuos
plot(m_cover, which = 1) #Exploro residuos vs fitted values. Tiene que dar una línea plana, sin patrón 
plot(m_cover, which = 2) # QQ-Plot de residuos
plot(m_cover, which = 4)  # Cook's distance (problemática si >1 o >4/n). Repetir el modelo sin ese punto

# Validar con DHARMa 
residuos_cover <- simulateResiduals(fittedModel = m_cover)
plot(residuos_cover)
testCategorical(residuos_cover, catPred = arb$forty) #mejor para var indep categórica

# Veo resultados del modelo
anova_m_cover

# Post-hoc (solo si es significativo)
mi_emmeans<-emmeans(m_cover, pairwise ~ forty, adjust = "Tukey")
cld(mi_emmeans, Letters = letters, decreasing = FALSE) # Asignar letras de menor a mayor

## 3. Richness (Poison)

m_riq_poisson <- glm(richness ~ forty, data = arb, family = poisson(link = "log"))

# Diagnóstico de residuos
residuos_richness <- simulateResiduals(fittedModel = m_riq_poisson)
plot(residuos_richness) 
testCategorical(residuos_richness, catPred = arb$forty) #mejor para var indep categórica

# Resultado del modelo
anova(m_riq_poisson, test = "Chisq") # Usamos test = "F" para Quasipoisson (o "Chisq" si fue Poisson puro)


## 4. Shannon 

# modelo lienal
m_shannon <- lm(shannon ~ forty, data=arb)
anova_m_shannon <- anova(m_shannon)

# Exploro residuos
plot(m_shannon, which = 1) #Exploro residuos vs fitted values. Tiene que dar una línea plana, sin patrón 
plot(m_shannon, which = 2) # QQ-Plot de residuos
plot(m_shannon, which = 4)  # Cook's distance (problemática si >1 o >4/n). Repetir el modelo sin ese punto

# Validar con DHARMa 
residuos_shannon <- simulateResiduals(fittedModel = m_shannon)
plot(residuos_shannon)

# Veo resultados del modelo
anova_m_shannon

# Post-hoc (solo si es significativo)
mi_emmeans<-emmeans(m_shannon, pairwise ~ forty, adjust = "Tukey")
cld(mi_emmeans, Letters = letters, decreasing = FALSE) # Asignar letras de menor a mayor





