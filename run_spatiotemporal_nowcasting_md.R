#@------------ rodar modelos de nowcasting --------------@#
library(future.apply)
library(fs)
if(!require ('tidyverse')) {install.packages('tidyverse')};library('tidyverse')
if(!require ('data.table')) {install.packages('data.table')};library('data.table')
if(!require ('purrr')) {install.packages('purrr')};library('purrr')
if(!require ('readr')) {install.packages('readr')};library('readr')
if(!require ('vroom')) {install.packages('vroom')};library('vroom')
if(!require ('readxl')) {install.packages('readxl')};library('readxl')
if(!require ('sf')) {install.packages('sf')};library('sf')
# if(!require ('rgdal')) {install.packages('rgdal')};library('rgdal')
if(!require ('spdep')) {install.packages('spdep')};library('spdep')
# if(!require ('rgeos')) {install.packages('rgeos')};library('rgeos')
if(!require ('INLA')) {install.packages('INLA')};library('INLA')

source("X:/CCD/CVE/RESPIRATORIAS/05_SRAG_SISTEMA_DE_ALERTA/00000projeto_SRAG/2_rotinas_nowcasting/ncTOOLS.R")
setwd("X:/CCD/CVE/RESPIRATORIAS/05_SRAG_SISTEMA_DE_ALERTA/00000projeto_SRAG/")
source("../03_script/fct/get.intensity.R")
source("../03_script/fct/plot.forecast.R")
source("../03_script/fct/nowcasting.summary_cir.R")
setwd("X:/CCD/CVE/RESPIRATORIAS")
####################### objetos espaciais ########################
lshp <- list()
## CIR
cir <-read_excel("05_SRAG_SISTEMA_DE_ALERTA/00_dados_auxiliares/DRS_GVS_CEREST_RRAS_CIR_GVE_MUNICIPIO_MATRIZ.xls")
cir <- cir |> select(Cod6, RS_CIR, COD_CIR, DRS)|> rename(CO_MUN_RES=Cod6)
mapa_cir<-read_sf("05_SRAG_SISTEMA_DE_ALERTA/00_dados_auxiliares/CIR/CIR_UTM.shp")
names(mapa_cir) <- tolower(names(mapa_cir))
mapa_cir <- rename(mapa_cir,cod_space=cod_cir)
lshp$cir <- mapa_cir

## DRS
f_gsub <- \(vstring){
    vstring %>% gsub("Ç","C",.) %>%
        gsub("Í","I",.) %>%
        gsub("Ã","A",.) %>%
        gsub("É","E",.) %>%
        stringi::stri_trans_general(id = "Latin-ASCII")
}
load("X:/CCD/CVE/RESPIRATORIAS/SINDROME GRIPAL/COVID_R/nowcasting-workflow/dados_auxiliares/shp_drs.RData")
drs_shp$cod_space<-toupper(drs_shp$X17DRS) %>% f_gsub
lshp$drs <- select(drs_shp,cod_space)
setwd("X:/CCD/CVE/RESPIRATORIAS/05_SRAG_SISTEMA_DE_ALERTA/00000projeto_SRAG/")

#@---------- base de dados ---------@#

lcsv_prontos <- list.files(path="artigo_nowcasting_espaco_temporal/janela_preditiva_por_sepi_2025e2026/",
                           pattern=".csv",
                           recursive = TRUE,
                           full.names = TRUE)
names(lcsv_prontos) <- lcsv_prontos
lcsv_prontos <- lapply(lcsv_prontos,read_csv2)

#@--------- ajuste dos modelos ------@#
f_mat_viz <- \(dfdata,sfobj=mapa){
    if(length(intersect(sfobj$cod_space,
                        unique(dfdata$cod_space)))==length(unique(sfobj$cod_space))){
        nb <- poly2nb(sfobj)
        nb2INLA("map.adj", nb)
        g <- inla.read.graph(filename = "map.adj")
        return(g)
    }else{
        cat("não há total correspondência dos locais da base e do mapa")
    }
}
f_ajustar <- \(vf,dfinla,distfam="nbinomial"){
    resultado <- try(
        INLA::inla(vf,
                   family = "nbinomial",
                   data = dfinla,
                   control.predictor = list(link = 1, compute = TRUE),
                   control.compute = list(config = TRUE, waic = TRUE, dic = TRUE),
                   control.family = list(
                       hyper = list("theta" = list(prior = "loggamma",
                                                   param = c(0.001, 0.001)))
                   )
        ),
        silent = TRUE
    )
    if(inherits(resultado, "try-error")) {
        return(FALSE)
    }
    return(resultado)
}
g_cir <- f_mat_viz(dfdata = lcsv_prontos[[1]], sfobj = mapa_cir)
nTime = 12
ndelay = 11
f_ajustar2 <- \(vpath_csvi){
    #
    lcsvi <- lcsv_prontos[[vpath_csvi]]
    # formulas
    lf <- list()
    lf$md1 <- Y ~ 1 + # baseline do nowcaster
        f(Time,
          model = "rw2",
          hyper = list(prec = list(prior = "loggamma", param = c(0.001, 0.001))),
          group = idarea, control.group = list(model = "iid")) +
        f(delay,
          model = "rw1",
          hyper = list(prec = list(prior = "loggamma", param = c(0.001, 0.001))),
          group = idarea2, control.group = list(model = "iid")
          )
    lf$md2 <- Y ~ 1 + # modelos da Tati Portela
        f(Time,
          model = "rw2",
          hyper = list(prec = list(prior = "loggamma", param = c(0.001, 0.001))),
          group = idarea, control.group = list(model = "iid")
          ) +
        f(delay,
          model = "rw1",
          hyper = list(prec = list(prior = "loggamma", param = c(0.001, 0.001))),
          group = idarea2, control.group = list(model = "iid")
          ) +
        f(idarea3, model = "besag", graph = g)
    lf$md3 <- Y ~ 1 + # interação espaço temporal
        f(Time,
          model = "rw2",
          hyper = list(prec = list(prior = "loggamma", param = c(0.001, 0.001))),
          group = idarea,
          control.group = list(model = "besag",graph = g)) +
        f(delay,
          model = "rw1",
          hyper = list(prec = list(prior = "loggamma", param = c(0.001, 0.001))),
          group = idarea2, control.group = list(model = "iid")) +
        f(idarea3, model = "besag", graph = g)
    lf$md4 <- Y ~ 1 + # interação espaço-temporal e espaço-atraso
        f(Time,
          model = "rw2",
          hyper = list(prec = list(prior = "loggamma", param = c(0.001, 0.001))),
          group = idarea,
          control.group = list(model = "besag",graph = g)
          ) +
        f(delay,
          model = "rw1",
          hyper = list(prec = list(prior = "loggamma", param = c(0.001, 0.001))),
          group = idarea2,
          control.group = list(model = "besag",graph = g)) +
        f(idarea3, model = "besag", graph = g)
    #
    lmd <- lapply(lf,f_ajustar,dfinla=lcsvi)
    #
    vpath <- gsub(".csv",".rds",vpath_csvi) %>%
        gsub("janela_preditiva_por_sepi_2025e2026","modelos_ajustados",.)
    saveRDS(lmd,file=vpath)
}
plan(multisession, workers = 8)
future_lapply(names(lcsv_prontos)[3:length(lcsv_prontos)],
              f_ajustar2,
              future.packages = c("INLA"),
              future.seed=TRUE,
              future.globals = TRUE
              )
plan(sequential)

lcsv_prontos <- list.files(path="artigo_nowcasting_espaco_temporal/modelos_ajustados/",
                           pattern=".rds",
                           recursive = TRUE,
                           full.names = TRUE)
