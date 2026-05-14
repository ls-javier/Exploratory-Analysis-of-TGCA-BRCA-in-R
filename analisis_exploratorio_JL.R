### Actividad Unidad 1, Modulo 4
## Uso de las herramientas R y RStudio para la investigacion biomedica 
# Nombre y apellidos: JAVIER LUQUE SERRANO

####################################################
# Cargar librerias necesarias
library(readr)
library(dplyr)

### 1. Lectura del archivo nationwidechildrens.org_clinical_patient_brca.txt en data frame 'breast_data'
col_names <- names(read_tsv("D:\\Académico\\Universitario\\Master en Bioinformática\\Cursos\\Módulo 4. Metodología de la Investigación I\\Actividades\\Actividad 1. Herramientas en R para análisis exploratorio/nationwidechildrens.org_clinical_patient_brca.txt", n_max=1, show_col_types = FALSE))
breast_data <- read_tsv("D:\\Académico\\Universitario\\Master en Bioinformática\\Cursos\\Módulo 4. Metodología de la Investigación I\\Actividades\\Actividad 1. Herramientas en R para análisis exploratorio/nationwidechildrens.org_clinical_patient_brca.txt", col_names=col_names, show_col_types = FALSE,
                        na=c("NA","","[Not Applicable]","[Not Available]","[Unknown]","[Not Evaluated]","Indeterminate","[Discerpancy]"), skip=3)

# Comprobar dimension y clase
dim(breast_data)
class(breast_data)

### 2 y 3. Centradonos en la variable ajcc_pathologic_tumor_stage, crear un nuevo data frame (breast_data_stage) que contenga como variables la edad de diagnostico,
### el estadio del tumor y una variable que agrupe los diferentes estadios en cinco.
breast_data_stage <- breast_data %>% mutate(
  stage = case_when(
    ajcc_pathologic_tumor_stage == "Stage I" | ajcc_pathologic_tumor_stage == "Stage IA" | ajcc_pathologic_tumor_stage == "Stage IB" ~ "Stage I",
    ajcc_pathologic_tumor_stage == "Stage II" | ajcc_pathologic_tumor_stage == "Stage IIA" | ajcc_pathologic_tumor_stage == "Stage IIB" ~ "Stage II",
    ajcc_pathologic_tumor_stage == "Stage III" | ajcc_pathologic_tumor_stage == "Stage IIIA" | ajcc_pathologic_tumor_stage == "Stage IIIB" | ajcc_pathologic_tumor_stage == "Stage IIIC" ~ "Stage III",
    ajcc_pathologic_tumor_stage == "Stage IV" ~ "Stage IV",
    ajcc_pathologic_tumor_stage == "Stage X" ~ NA
  )
) %>% select(gender, age_at_diagnosis, stage)

# Guardar archivo
write_csv(breast_data_stage, "breast_data_stage.csv")

# Comprobamos cuantos valores NA hay en la columna "stage"
print(paste("Hay ",sum(is.na(breast_data_stage$stage)), " valores NA en la columna 'stage'."))

# Comprobamos que el numero de filas de ambos datasets coincide
nrow(breast_data)==nrow(breast_data_stage)

# Comprobamos que el orden de las filas se mantiene en ambos datasets
all(breast_data$age_at_diagnosis == breast_data_stage$age_at_diagnosis)

# Vemos el nombre de las columnas, dimension y clase del nuevo dataframe 
head(colnames(breast_data_stage))
dim(breast_data_stage)
class(breast_data_stage)


### 4. Analisis exploratorio de diagrama de cajas (boxplot)
boxplot(breast_data_stage$age_at_diagnosis ~ breast_data_stage$stage, main="Diagrama de cajas para la variable edad de diagnóstico en función del estadio", 
        xlab="Estadio", ylab="Edad de diagnóstico", col="orange")

# Contamos el numero de observaciones que hay dentro de cada grupo
stage_counts <- breast_data_stage %>%
  group_by(stage)%>%
    summarise(count=n())
print(stage_counts)


### 5. Estudio de la edad media de diagnostico para cada estadio de la enfermedad
tapply(breast_data_stage$age_at_diagnosis, breast_data_stage$stage, mean)


### 6. Test de comparacion de medias muestrales independientes para el estudio de diferencias en la edad de diagnostico cuando se compara el estadio I y estadio III.
# Creamos un vector con las edades de diagnostico en los estadios 1 y 3
age_1 <- breast_data_stage %>% filter(stage=="Stage I") %>% select(age_at_diagnosis) %>% unlist
age_3 <- breast_data_stage %>% filter(stage=="Stage III") %>% pull(age_at_diagnosis) # Dos formas de obtener un vector a partir de una lista

# Calculamos las medias muestrales de cada grupo
mean_age_1 <- mean(age_1, na.rm = TRUE)
print(mean_age_1)
mean_age_3 <- mean(age_3, na.rm = TRUE)
print(mean_age_3)

# Estudiamos la independencia en las medias de cada uno de los vectores
diff <- mean_age_1 - mean_age_3
print(paste("La diferencia entre las medias muestrales de la edad en el estadio I y el III es de ", diff))

# Calculamos la normalidad de las muestras de manera independiente mediante el test Shapiro-Wilk
norm_1 = shapiro.test(age_1) # p-valor > 0.05
norm_3 = shapiro.test(age_3) # p-valor < 0.05

# Calculamos la varianza de ambas muestras
var_1 = var(age_1)
var_3 = var(age_3)

if (norm_1$p.value < 0.05 & norm_3$p.value < 0.05)){
  print("Las distribuciones de ambas muestras cumplen la normalidad.")
  print("Se calculará la homocedasticidad mediante el t-test.")
  var.test(age_1, age_3)
}else {
  print(paste("Ambas distribuciones son normales:",(norm_1$p.value > 0.05 & norm_3$p.value > 0.05)))
  print("Por lo tanto, se hará el test de Levene")
  # Como hay un p-valor > 0.05, la distribución de esa muestra no es normal, por lo que se hará el test de Levene
  # para analizar la homocedasticidad de las muestras
  library(car)
  reduced_data <- filter(breast_data_stage, stage == "Stage I" | stage == "Stage III")
  leveneTest(age_at_diagnosis ~ stage, data=reduced_data)
}

# Se utilizará el test de Wilcoxon ya que las muestras del estadio III no siguen una distribución normal,
# pero segun el test de Levene, si tienen la misma varianza
wilcox.test(age_1,age_3)

# Se compara con el t-test porque el numero de muestras de ambos grupos es >30
t.test(age_1, age_3)


### 7. Analisis de supervivencia
# En primer lugar, cargamos las librerias survival, para el estimador; y survminer, para la representacion
library(survival)
library(survminer)

# Modificamos el dataframe para quedarnos con las columnas que nos interesan y crear nuevas en funcion de estas
breast_data_survival <- breast_data %>% select(vital_status, death_days_to, last_contact_days_to, pr_status_by_ihc) %>%
  mutate(status = case_when(
    vital_status == "Alive" ~ 1,
    vital_status == "Dead" ~ 2
  ),
  time = case_when(
    vital_status == "Alive" ~ last_contact_days_to,
    vital_status == "Dead" ~ death_days_to
  ), pr = pr_status_by_ihc)

# Se construye ahora el objeto (funcion) de datos de supervivencia
survObj <- Surv(breast_data_survival$time, breast_data_survival$status)
# Creamos la funcion que define la curva de supervivencia con la aproximacion Kaplan Meier
sfit <- survfit(survObj ~ pr, data=breast_data_survival)

# Representamos el grafico de supervivencia
ggsurvplot(sfit, pval = TRUE, risk.table = TRUE, title = "Curva de Kaplan Meier para la supervivencia del Cáncer de Mama considerando PR")
