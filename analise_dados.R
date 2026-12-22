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


##@@------ consolidado ----@@##

##Base cir
cir<-read_excel("X:/CCD/CVE/RESPIRATORIAS/05_SRAG_SISTEMA_DE_ALERTA/00_dados_auxiliares/DRS_GVS_CEREST_RRAS_CIR_GVE_MUNICIPIO_MATRIZ.xls")
cir<- cir |> select(Cod6, RS_CIR, COD_CIR,ID_MUNICIP)|>
    rename(CO_MUN_RES=Cod6,
           cod_cir=COD_CIR)

#### dados de população para calcular a incidência
oname <- load("X:/CCD/CVE/RESPIRATORIAS/13_PROJ_SARAMPO/4_bases/pop_sarampo_novo.RData")
dfpop <- get(oname);rm(list=oname);gc()
dfpop <- dfpop %>%
    # filter(Ano %in% 2025:2026) %>%
    filter(Ano == 2025) %>%
    group_by(ID_MUN) %>%
    summarise(pop = sum(POP)) %>%
    inner_join(.,cir,by=c("ID_MUN"="ID_MUNICIP")) %>%
    group_by(cod_cir) %>%
    summarise(pop = sum(pop)) %>%
    rename(cod_space=cod_cir)

##Base bruta do dia: consolidado em relação às bases usadas nas analises
load("X:/CCD/CVE/RESPIRATORIAS/01_SRAG/4_bases/boletim.RData")
# seleção das colunas necessárias
conso <- boletim %>% select(CO_MUN_RES, DT_SIN_PRI, DT_NOTIFIC) %>%
    filter(DT_SIN_PRI>="2024-12-01") %>% # a análise se restringe aos anos de 2025 e 2026
    left_join(cir, by="CO_MUN_RES") %>% # merge com as informações de CIR
    mutate( # padronização
        sepi=epiweek(DT_SIN_PRI),
        aepi=epiyear(DT_SIN_PRI)
    ) %>%
    rename(cod_space=cod_cir) %>%
    group_by(sepi,aepi,cod_space) %>%
    summarise(consolidado=n(),.groups = "drop") %>%
    inner_join(.,y=dfpop)
rm(boletim);gc()

# função para pegar apenas as semanas em que não há defasagem da semana mais recente
checar_defasagem_epi <- \(dfi){
    # Converte o rótulo (sepi, aepi) para o domingo de início daquela semana epidemiológica
    rotulo_to_dt_ini <- function(sepi_num, aepi_num) {
        ini_ano <- as.Date(sprintf("%04d-01-01", as.integer(aepi_num)))
        # Encontra o domingo da Semana 1 epidemiológica do ano aepi_num
        dom_sem1 <- floor_date(ini_ano, unit = "week", week_start = 7)
        if (epiweek(dom_sem1) != 1L) {
            dom_sem1 <- dom_sem1 + weeks(1)
        }
        dom_sem1 + weeks(as.integer(sepi_num) - 1L)
    }

    # Processa uma única linha de dfi
    processar_linha <- function(caminho, sepi_rot, aepi_rot, sepi0_rot) {
        df_topred <- read_csv2(caminho, show_col_types = FALSE) %>%
            mutate(date_event = as.Date(date_event)) %>%
            filter(!is.na(date_event))

        if (nrow(df_topred) == 0) {
            return(tibble(
                paths = caminho,
                sepi0_rotulo = sepi0_rot,
                dt_max_evento = as.Date(NA),
                dt_ini_sem_evento = as.Date(NA),
                sepi_max_evento = NA_integer_,
                aepi_max_evento = NA_integer_,
                sepi0_max_evento = NA_character_,
                defasagem_semanas = NA_real_,
                diff_ano_epi = NA_integer_,
                defasagem_exata_1_sem = NA
            ))
        }

        dt_max <- max(df_topred$date_event)
        dt_ini_ev <- floor_date(dt_max, unit = "week", week_start = 7)
        sepi_ev <- epiweek(dt_max)
        aepi_ev <- epiyear(dt_max)
        sepi0_ev <- paste(sepi_ev, aepi_ev, sep = "_")

        dt_ini_rot <- rotulo_to_dt_ini(sepi_rot, aepi_rot)
        def_sem <- as.numeric(difftime(dt_ini_rot, dt_ini_ev, units = "weeks"))

        tibble(
            paths = caminho,
            sepi0_rotulo = sepi0_rot,
            dt_max_evento = dt_max,
            dt_ini_sem_evento = dt_ini_ev,
            sepi_max_evento = sepi_ev,
            aepi_max_evento = aepi_ev,
            sepi0_max_evento = sepi0_ev,
            defasagem_semanas = def_sem,
            diff_ano_epi = as.integer(aepi_rot) - aepi_ev,
            defasagem_exata_1_sem = (def_sem == 1)
        )
    }

    purrr::pmap_dfr(
        list(dfi$paths, dfi$sepi, dfi$aepi, dfi$sepi0),
        processar_linha
    )
}
f_vpaths_2_df <- \(vpaths){
    tibble(paths = vpaths) %>%
        mutate(
            base_nome = tools::file_path_sans_ext(basename(paths))
        ) %>%
        separate_wider_delim(
            cols = base_nome,
            delim = "_",
            names = c("sepi", "aepi"),
            cols_remove = FALSE
        ) %>%
        mutate(sepi0 = paste(sepi, aepi, sep = "_"))
    }

################################################################################
############################ resultados da modelagem ###########################
################################################################################

#@------ janelas preditivas ---------@#
l_janelaspred <- list.files(
    "artigo_nowcasting_espaco_temporal/janela_preditiva_por_sepi_2025e2026",
    pattern = "\\.csv$",
    full.names = TRUE
)

df_janpred <- f_vpaths_2_df(l_janelaspred)

# todos as semanas epidemiológicas avaliadas (n=97)
res_janpred <- checar_defasagem_epi(df_janpred) %>%
    select(sepi0_rotulo,defasagem_semanas) %>%
    separate_wider_delim(
        cols=sepi0_rotulo,
        delim = "_",
        names = c("sepi", "aepi"),
        cols_remove = FALSE
    )

# filtrar apenas aquelas em que a janela epidemiológica coincide com a semana mais recente simulada
# LEMBRANDO: é rm os dados da sem corrente, incomp, e então é feito um nowcasting das semanas completas
#@ e um forecasting de 1 semana para predizer a semana
max_sepi <- filter(conso,aepi==2026) %>% filter(sepi==max(sepi)) %>% pull(sepi) %>% unique
res_janpred_filtered <- filter(res_janpred,defasagem_semanas==0)
res_janpred_filtered <- bind_rows(
    filter(res_janpred_filtered,aepi==2025),
    filter(res_janpred_filtered,aepi==2026 & sepi<=(max_sepi-10))
    )
f_summ0 <- \(dfi,nround=1){
    dfi %>%
        summarise(n= n(),
                  cob50=round(sum(interval_coverage_50*100)/n(),nround),
                  cob95=round(sum(interval_coverage_95*100)/n(),nround),
                  WIS=round(median(wis),nround),
                  dispersao=round(median(dispersion),nround),
                  subprev=round(median(underprediction),nround),
                  superprev=round(median(overprediction),nround),
                  MAE=round(median(ae_median),nround))
}


f_summary <- \(dfi,nm_base){
    suma_cir<- dfi %>%
        group_by(date_event) %>%
        f_summ0 %>%
        mutate(base = nm_base)

    suma_cir3<- dfi %>%
        group_by(cod_space) %>%
        f_summ0 %>%
        mutate(base = nm_base)


    summa_cir2<- dfi %>%
        f_summ0 %>%
        mutate(base = nm_base)

    list("summ_byweek" = suma_cir,
         "summ_bycir" = suma_cir3,
         "summ_byESP" = summa_cir2
         )
}

# Todos
l_prontos <- list.files(path="artigo_nowcasting_espaco_temporal/avaliacao_oportuna_e_consolidada/",
                        pattern=".rds",
                        recursive = TRUE,
                        full.names = TRUE)
df_mdfeitos <- f_vpaths_2_df(l_prontos) %>%
    inner_join(res_janpred_filtered,by=c("aepi","sepi")) %>%
    select(paths:sepi0)

##########################################
#@----- resultados consolidados --------@#
##########################################


f_leitura_e_summario <- \(vpath){
    # vpath <- df_mdfeitos$paths[1]
    #@----
    lpredmd <- readRDS(vpath)
    #@----
    lres <- lapply(lpredmd$metricas_predicao,
                   f_summary,
                   nm_base=gsub("\\.rds","",fs::path_file(vpath))
                   )
    lapply(names(lres),\(li){
        lapply(lres[[li]],mutate,md=li)
        })
}


# f_leitura_e_summario(vpath=df_mdfeitos$paths[1])

plan(multisession, workers = 10)
lsumm_prontos <- future_lapply(
    df_mdfeitos$paths,
    f_leitura_e_summario,
    future.seed=TRUE,
    future.globals = TRUE
    )
plan(sequential)
lunlist <- unlist(lsumm_prontos,recursive = FALSE)
nmdf <- c("summ_byweek", "summ_bycir", "summ_byESP")
res <- lapply(nmdf, \(nm) {
    rbindlist(lapply(lunlist, "[[", nm), use.names = TRUE, fill = TRUE)
})

lapply(names(res),\(li){
    dftow <- res[[li]]
    write_csv2(dftow,
               file=paste0("artigo_nowcasting_espaco_temporal/resultados/",li,".csv"))
})



##########################################
#@----- resultados oportunos --------@#
##########################################

loport <- lapply(df_mdfeitos$paths,\(li){
    lres <- readRDS(li)
    lres$tab_sel %>%
        mutate(base = path_file(li) %>% gsub("\\.rds","",.))
}) %>% rbindlist()
write_csv(loport,file="artigo_nowcasting_espaco_temporal/resultados/aval_oportuna.csv")


##########################################
####@----- gráficos e tabelas --------@###
##########################################
setwd("X:/CCD/CVE/RESPIRATORIAS/05_SRAG_SISTEMA_DE_ALERTA/00000projeto_SRAG")
df_aoport <- read_csv("./artigo_nowcasting_espaco_temporal/resultados/aval_oportuna.csv") %>%
    relocate(base) %>%
    select(base:peso_WAIC,starts_with("R2"),Moran_I:p_value)

df_aoport %>%
    filter(delta_WAIC==0) %>%
    count(modelo)
