#@-----------------------------------------------------------------------------@#
#@------------------------------ SETUP ----------------------------------------@#
#@-----------------------------------------------------------------------------@#
############################# pacotes e funções #################################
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

###########################################
####### bases de dados pré-tratados #######
###########################################
#@---- leitura descritiva das bases disponíveis ----@#
#AIM: essa função lê e padroniza as cols dos boletins já processados e salvados em RData
f_extract_boletim_date <- \(paths){
    validacao <- ymd(paths)
    if(any(is.na(validacao))){
        vinprocess <- which(is.na(validacao))
        paths <- paths[vinprocess]
        # 1. Isolate the filename (removes directory path and extension)
        filenames <- str_remove_all(basename(paths), "\\.RData$|^sivep\\_bruto\\_")
        # 2. Extract raw date string following "boletim_" (strips whitespace)
        if(any(grepl("boletim_",filenames))){
            raw_dates <- str_trim(str_extract(filenames, "(?<=boletim_).*"))
        }else{
            raw_dates <- filenames
        }
        # 3. Standardize delimiters (replace underscores and spaces with hyphens)
        clean_dates <- str_replace_all(raw_dates, "[_\\s]+", "-")
        # 4. Parse mixed date formats flexibly using lubridate::parse_date_time
        # - Ymd: 2024-02-07
        # - ymd: 23-09-06
        # - dmy: 02-08-2023 or 31-05-2023
        parsed_dates <- parse_date_time(clean_dates, orders = c("Ymd", "ymd", "dmy"))
        # 5. Return strictly as Date class (YYYY-MM-DD / ymd format)
        validacao[vinprocess] <- as.Date(parsed_dates)
        return(as.Date(validacao))
    }else{
        return(validacao)
    }
}
f_loadrepo <- \(vpath="01_SRAG/4_bases/bases_diarias_sivep/"){
    lpaths <- list.files(path=vpath,
                         pattern = "RData",
                         full.names = TRUE)
    lpaths <- lpaths[!grepl("DBF",lpaths)]
    data.frame(paths=lpaths) %>%
        mutate(data=gsub(
            paste0(vpath,"/sivep_bruto_|\\.RData"),
            "",
            paths
        ),
        data=f_extract_boletim_date(data),
        aepi=epiyear(data),
        sepi=epiweek(data))

}
f_loadrepo_dt <- \(vpath = "01_SRAG/4_bases/bases_diarias_sivep/") {
    #
    lpaths <- dir_ls(vpath, glob = "*.RData")
    lpaths <- lpaths[!grepl("DBF", lpaths)]
    #
    dt <- data.table(paths = as.character(lpaths))
    dt[, filename := path_file(paths)]
    dt[, data := f_extract_boletim_date(sub("^sivep_bruto_|\\.RData$", "", filename))]
    dt[, `:=`(
        aepi = epiyear(data),
        sepi = epiweek(data),
        filename = NULL # Remove coluna temporária
    )]
    return(dt)
}

vpaths <- c("X:/CCD/CVE/RESPIRATORIAS/01_SRAG/4_bases/bases_diarias_sivep",
            "X:/CCD/CVE/RESPIRATORIAS/01_SRAG/4_bases/bases_diarias_sivep_apartir2024"#,
            #"C:/Users/dpmori/Desktop/desenvolvimento_projeto_SRAG/organizando_bases/rdata"#,
            # "C:/Users/dpmori/Desktop/desenvolvimento_projeto_SRAG/bases_brutas_Tati", #ok
            # "C:/Users/dpmori/Desktop/desenvolvimento_projeto_SRAG/bases_antigas/bases_diarias_sivep", #ok
            # "C:/Users/dpmori/Desktop/desenvolvimento_projeto_SRAG/bases_antigas/tratadas_forescan", #ok
            # "C:/Users/dpmori/Desktop/desenvolvimento_projeto_SRAG/bases_antigas/ForScan_bases/Base_pre_trim_forecasting/bases_tratadas",#ok
            # "C:/Users/dpmori/Desktop/desenvolvimento_projeto_SRAG/bases_antigas/ForScan_bases/Base_pre_trim_forecasting/brutas",#ok
            # "C:/Users/dpmori/Desktop/desenvolvimento_projeto_SRAG/bases_antigas/Valida_Now_For/pos_trim_tratadas", #ok
            # "C:/Users/dpmori/Desktop/desenvolvimento_projeto_SRAG/bases_antigas/Valida_Now_For/Pre_trim/Brutas", #ok
            # "C:/Users/dpmori/Desktop/desenvolvimento_projeto_SRAG/bases_antigas/Valida_Now_For/Pre_trim/bases_tratadas" #ok
)
##@ 1) leitura das informações dos RDatas
lboletins <- lapply(vpaths,f_loadrepo_dt)
names(lboletins) <- vpaths
# analise exploratória: num de sepi por aepi e repo
lapply(lboletins,\(li){
    unique(li[, .(sepi, aepi)])[, .N, by = aepi]
})
# obs: existe sobreposição
#
vanos <- 2025:2026
ldf_anos <- lapply(vanos,\(li){
    lapply(lboletins,\(lbol){
        filter(lbol,aepi==li)
    }) %>%
        rbindlist() %>%
        group_by(aepi, sepi) %>%
        slice_max(order_by = data, with_ties = FALSE) %>%
        ungroup()
})
names(ldf_anos) <- vanos
df_summary <- lapply(ldf_anos,select,data:sepi) %>% rbindlist()
f_diffweeks <- \(vsepi){
    vdiff <- base::setdiff(1:52,vsepi) %>% sort()
    paste(vdiff,collapse = ", ")
}
df_summary[,
           .(nsepi=.N,
             min_sepi=min(sepi),
             max_Sepi=max(sepi),
             faltantes_sepi=f_diffweeks(sepi)),
           by=aepi][aepi%in%2024:2026]
#

#@--- Padronização e salvamento ----@#
# função para fazer a contagem
f_tally <- \(vcolname,
             dfi,
             vcolsid = c("date_report","date_onset","COD_CIR")
){
    dftally <- dfi[, .(n = .N), by = c(vcolsid, vcolname)]
    pivot_wider(dftally,
                names_from=all_of(vcolname),
                #names_prefix=paste0(vcolname,"_"),
                values_from = "n")
}
# função para leitura e salvamento
f_read_and_write <- \(pathi,
                      vrepo0="X:/CCD/CVE/RESPIRATORIAS/05_SRAG_SISTEMA_DE_ALERTA/00000projeto_SRAG/artigo_nowcasting_espaco_temporal/janela_preditiva_por_sepi_2025e2026/"){
    # setup # pathi <- ldf_anos[["2026"]]$paths[1]
    ## objeto de referência espacial das áreas
    if(!any(grepl("^cir$",ls()))){
        if(!require ('readxl')) {install.packages('readxl')};library('readxl')
        cir <-read_excel("X:/CCD/CVE/RESPIRATORIAS/05_SRAG_SISTEMA_DE_ALERTA/00_dados_auxiliares/DRS_GVS_CEREST_RRAS_CIR_GVE_MUNICIPIO_MATRIZ.xls")
        cir <- cir |> select(Cod6, RS_CIR, COD_CIR, DRS)|> rename(CO_MUN_RES=Cod6)
    }
    #
    #@---- carregamento e padronização pactuada pela DVRESP com a prodesp ----@#
    oname <- load(pathi)
    dfinput <- get(oname);rm(list=oname);gc()
    dfinput <- f_rotina_01SRAG(dfinput) # aqui vai aplicar os critérios etiológicos pós COVID-19
    dfinput <- as.data.table(dfinput)

    # coluna date_base = data de disponibilidade da base de dados
    v_dtref <- f_extract_boletim_date(pathi)

    #@---- padronização para padronizaçaõ dos dados -----@
    dfinput <- dfinput %>%
        mutate(date_report = pmax(DT_DIGITA, DT_NOTIFIC, na.rm = TRUE),
               date_onset=DT_SIN_PRI,
               date_release=v_dtref,
               idade = ifelse(idade>130,NA,idade)#,
               #drs = f_gsub(drs)
               ) %>%
        select(date_onset, date_report, date_release, ID_MN_RESI, CO_MUN_RES, classi, idade) %>%
        inner_join(.,select(cir,-DRS), by="CO_MUN_RES") %>%
        drop_na(starts_with("date"))
    names(dfinput) <- tolower(names(dfinput))

    #@------- padronização per se ------------@#

    dfoutput <- f_padronizacao_dados(dfdata=dfinput,cod_space="cod_cir")
    #
    aepi <- epiyear(v_dtref)
    sepi <- epiweek(v_dtref)
    #
    #
    if(!dir.exists(vrepo)) dir.create(vrepo0)
    fwrite(dfoutput,
           file = paste0(vrepo0,sepi,"_",aepi,".csv"),
           sep = ";",
           dec = ",",
           dateTimeAs = "ISO",
           na = "NA")
}



#####
lcsv_prontos <- list.files(path="artigo_nowcasting_espaco_temporal/janela_preditiva_por_sepi_2025e2026/",
                           pattern=".csv",
                           recursive = TRUE,
                           full.names = TRUE)
for (li in ldf_anos) {
    for (x in li$paths) {
        print(x)
        res <- try(f_read_and_write(x), silent = FALSE)
    }
}
####