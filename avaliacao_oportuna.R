################################################################################
###############@----- avaliação oportuna -----------@###########################
################################################################################

#@--------- SETUP -------------@#
library(future.apply)
library(fs)
library(zoo)
if(!require ('tidyverse')) {install.packages('tidyverse')};library('tidyverse')
if(!require ('data.table')) {install.packages('data.table')};library('data.table')
if(!require ('purrr')) {install.packages('purrr')};library('purrr')
if(!require ('readr')) {install.packages('readr')};library('readr')
if(!require ('vroom')) {install.packages('vroom')};library('vroom')
if(!require ('readxl')) {install.packages('readxl')};library('readxl')
if(!require ('sf')) {install.packages('sf')};library('sf')
# if(!require ('rgdal')) {install.packages('rgdal')};library('rgdal')
if(!require ('spdep')) {install.packages('spdep')};library('spdep')
if(!require ('scoringutils')) {install.packages('scoringutils')};library('scoringutils')
if(!require ('INLA')) {install.packages('INLA')};library('INLA')

source("X:/CCD/CVE/RESPIRATORIAS/05_SRAG_SISTEMA_DE_ALERTA/00000projeto_SRAG/2_rotinas_nowcasting/ncTOOLS.R")
setwd("X:/CCD/CVE/RESPIRATORIAS/05_SRAG_SISTEMA_DE_ALERTA/00000projeto_SRAG/")
source("../03_script/fct/get.intensity.R")
source("../03_script/fct/plot.forecast.R")
gg.cir <- function(x, dados, idx){
    data.aux <- dados
    Tmin <- min(dados$Time[idx])
    data.aux$Y[idx] <- x
    data.aggregated <- data.aux |>
        ## Selecionando apenas os dias faltantes a partir
        ## do domingo da respectiva ultima epiweek
        ## com dados faltantes
        dplyr::filter(Time >= Tmin  ) |>
        dplyr::group_by(Time, date_event, cod_space, idarea) |>
        dplyr::summarise(
            Y = sum(Y), .groups = "keep"
        )
    return(data.aggregated)
}
nowcasting.summary <- function(trajetory, cir = F){

    total.summy <- trajetory |>
        dplyr::group_by(Time, date_event, sample) |>
        dplyr::summarise(Y = sum(Y, na.rm = T)) |>
        dplyr::group_by(Time, date_event) |>
        dplyr::summarise(Median = stats::median(Y, na.rm = T),
                         LI = stats::quantile(Y, probs = 0.025, na.rm = T),
                         LS = stats::quantile(Y, probs = 0.975, na.rm = T),
                         LIb = stats::quantile(Y, probs = 0.25, na.rm = T),
                         LSb = stats::quantile(Y, probs = 0.75, na.rm = T),
                         .groups = "drop")
    if(cir){
        cir.summy <- trajetory |>
            dplyr::group_by(Time, date_event, cod_space, idarea) |>
            dplyr::summarise(Median = stats::median(Y, na.rm = T),
                             LI = stats::quantile(Y, probs = 0.025, na.rm = T),
                             LS = stats::quantile(Y, probs = 0.975, na.rm = T),
                             LIb = stats::quantile(Y, probs = 0.25, na.rm = T),
                             LSb = stats::quantile(Y, probs = 0.75, na.rm = T),
                             .groups = "drop")

        output <- list()
        output$total <- total.summy
        output$cir <- cir.summy

    }else{
        output<- list()
        output$total <- total.summy
    }


    return(output)
}
f_missing_triangle <- \(vsamples0,idx,n_missing){
    nomes_hyper <- names(vsamples0[[1]]$hyperpar)
    nome_size <- grep("size for the nbinomial", nomes_hyper, value = TRUE)
    lapply(
        X = vsamples0,
        FUN = function(x) {
            mu_miss <- exp(x$latent[idx])
            size_val <- x$hyperpar[[nome_size]]
            stats::rnbinom(n = n_missing, mu = mu_miss, size = size_val)
        }
    )
}
calc_bayes_r2_from_samples <- \(samples,
                                modelo = NULL,
                                dfinla = NULL,
                                resp_col = "Y"){
    if (is.null(samples) || isFALSE(samples) || length(samples) == 0 || !is.list(samples[[1]])) {
        return(data.frame(Mean = NA, SD = NA, Q2.5 = NA, Median = NA, Q97.5 = NA))
    }

    # 1. Tenta obter o vetor de resposta via dfinla ou via objeto do modelo
    y_vec <- NULL
    if (!is.null(dfinla) && resp_col %in% names(dfinla)) {
        y_vec <- dfinla[[resp_col]]
    } else if (!is.null(modelo) && inherits(modelo, "inla") &&
               !is.null(modelo$.args$data) && resp_col %in% names(modelo$.args$data)) {
        y_vec <- modelo$.args$data[[resp_col]]
    }

    if (is.null(y_vec)) {
        stop("Não foi possível obter a coluna de resposta. Passe 'dfinla' explicitamente.")
    }

    idx_obs <- which(!is.na(y_vec))
    nome_theta <- grep("size for the nbinomial", names(samples[[1]]$hyperpar), value = TRUE)

    r2_samples <- sapply(samples, function(s) {
        eta <- s$latent[paste0("Predictor:", idx_obs), 1]
        mu <- exp(eta)
        var_fit <- stats::var(mu)

        if (length(nome_theta) > 0) {
            theta <- s$hyperpar[[nome_theta[1]]]
            var_res <- mean(mu + (mu^2) / theta)
        } else {
            var_res <- mean(mu)
        }

        var_fit / (var_fit + var_res)
    })
    data.frame(
        Mean   = mean(r2_samples),
        # SD     = stats::sd(r2_samples),
        # Q2.5   = stats::quantile(r2_samples, 0.025, names = FALSE),
        Median = stats::median(r2_samples) #,
        # Q97.5  = stats::quantile(r2_samples, 0.975, names = FALSE)
    )
}

mapa_cir<-read_sf("X:/CCD/CVE/RESPIRATORIAS/05_SRAG_SISTEMA_DE_ALERTA/00_dados_auxiliares/CIR/CIR_UTM.shp")
names(mapa_cir) <- tolower(names(mapa_cir))
mapa_cir <- rename(mapa_cir,cod_space=cod_cir)

f_Moran_INLA <- \(md,
                  graph = mapa_cir,
                  id = "cod_space",
                  mdnm) {

    library(spdep)
    library(dplyr)

    # 1. Extrair dados e resíduos
    df <- md$.args$data
    df$residuals <- unlist(residuals(md))

    # 2. Calcular média dos resíduos por localidade
    df_res <- df %>%
        group_by(.data[[id]]) %>%
        summarise(
            mean_res = mean(residuals, na.rm = TRUE),
            .groups = "drop"
        )

    # 3. Recuperar estrutura de vizinhança do INLA
    nb <- spdep::poly2nb(graph)

    # 4. Construir lista de pesos espaciais
    listw <- nb2listw(nb, style = "W", zero.policy = TRUE)

    # 5. Teste de Moran
    moran_output <- moran.test(
        df_res$mean_res,
        listw,
        alternative = "two.sided",
        zero.policy = TRUE
    )

    # 6. Retornar resultados
    data.frame(
        md = mdnm,
        Moran_I = unname(moran_output$estimate["Moran I statistic"]),
        # Expectation = unname(moran_output$estimate["Expectation"]),
        # Variance = unname(moran_output$estimate["Variance"]),
        # Statistic = unname(moran_output$statistic),
        p_value = moran_output$p.value
    )
}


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
    filter(DT_SIN_PRI>="2024-10-01") %>% # a análise se restringe aos anos de 2025 e 2026
    left_join(cir, by="CO_MUN_RES") %>% # merge com as informações de CIR
    mutate( # padronização
        sepi=epiweek(DT_SIN_PRI),
        aepi=epiyear(DT_SIN_PRI)
        ) %>%
    rename(cod_space=cod_cir) %>%
    group_by(sepi,aepi,cod_space) %>%
    summarise(consolidado=n(),.groups = "drop")
rm(boletim);gc()

f_padro_dtevent <- \(df, vdt){
    # Permite passar o nome da coluna como string ("dt_sint") ou símbolo (dt_sint)
    col_sym <- if (is.character(vdt) && length(vdt) == 1) {
        sym(vdt)
        } else {
            enquo(vdt)
            }
    df %>%
        mutate(
            id_dt = paste(epiweek(!!col_sym),
                          epiyear(!!col_sym),
                          sep="-"),
            # Semana epidemiológica começa no domingo (wday = 1 com week_start = 7)
            dt_validacao = floor_date(!!col_sym, unit = "week", week_start = 7)
            )
    }
#
lmd_prontos <- list.files(path="artigo_nowcasting_espaco_temporal/modelos_ajustados/",
                          pattern=".rds",
                          recursive = TRUE,
                          full.names = TRUE)

################################################################################
########@----- avaliação oportuna e consolidada -----------@####################
################################################################################
f_predicao_inla <- \(vmd,vsamples){
    message(
        paste0("Modelo usado:",vmd$.args$formula)
    )
    # setup
    data.inla <- vmd$.args$data
    # Índices das células faltantes no triângulo de atraso
    index.missing <- which(is.na(data.inla$Y))
    n_missing0 <- length(index.missing)
    #
    # sampling from the approx post dist
    vector.samples0 <- f_missing_triangle(vsamples0 = vsamples,
                                          idx = index.missing,
                                          n_missing = n_missing0)
    # Calculate N_{a,t} for each triangle sample {N_{t,a} : t=Tactual-Dmax+1,...Tactual}
    tibble.samples.0 <- lapply(X = vector.samples0,
                               FUN = gg.cir,
                               dados = data.inla,
                               idx = index.missing)
    srag.pred.0 <- dplyr::bind_rows(tibble.samples.0, .id = "sample")
    #
    #@---- sumario de predicao -----@#
    # predição padrão
    now<-nowcasting.summary(srag.pred.0, cir = T) # 2 obj: total para o ESP por sepi; cir, por CIR e sepi
    dados<-now$cir |>
        dplyr::select(date_event, cod_space, Median, LI, LS, LIb, LSb)
    tabela<-data.frame(week=rep(1:length(unique(dados$date_event))), date_event=unique(dados$date_event))
    dados_j<-dplyr::full_join(dados, tabela) |>
        dplyr:: mutate(Median= round(Median),
                       LI=round(LI),   # .025
                       LS=round(LS),   # .975
                       LIb=round(LIb), # 0.25
                       LSb=round(LSb)) # 0.75
    # predição de media movel
    dados_j_mv = dados_j %>%
        dplyr::group_by(cod_space) %>%
        dplyr::arrange(date_event) %>%
        dplyr::mutate(Median_mv = round(rollmean(Median, k = 3, align = "right", fill = NA))) %>%
        dplyr::ungroup() %>%
        # avaliar se a melhor estratégia é essa mesmo
        dplyr::mutate(sepi=epiweek(date_event),
                      aepi=epiyear(date_event))
    #
    return(dados_j_mv)
}

f_aval_oport_e_prep <- \(vpathmd){
    # vpathmd <- lmd_prontos[[3]]
    #@---- setup -----@#
    # leitura
    lmd <- readRDS(vpathmd)
    # criação das predições a posteori
    l_samples_md <- lapply(lmd,
                           INLA::inla.posterior.sample,
                           n=1000)
    # função para calculo do R2
    f_R2bayes <- \(vnm){
        dfret <- calc_bayes_r2_from_samples(
            samples = l_samples_md[[vnm]],
            modelo = lmd[[vnm]]
            )
        names(dfret) <- paste0("R2_",names(dfret))
        dfret$md <- vnm
        return(dfret)
    }
    #
    #@--- rotinas -----@#
    #######################################
    ###### avaliação oportuna per se ######
    #######################################
    # tabela de seleção padrão
    df_ret <- f_tab_md_INLA(lmd)
    # gráficos de avaliação direta
    if(FALSE){
        lp <- lapply(names(lmd),\(li) f_diagplot(lmd[[li]],nome=li))
        grid.arrange(grobs=lp)
    }
    # R2 bayesiano Gelman et al. 2019
    dfR2 <- rbindlist(lapply(names(lmd),f_R2bayes))
    df_ret <- inner_join(df_ret,
                         dfR2,
                         by = c("modelo"="md")
                         )
    # I's Moran
    dfMoranI <- rbindlist(
        lapply(names(lmd),\(li){
            f_Moran_INLA(lmd[[li]],mdnm = li)
            }
            )
        )
    df_ret <- inner_join(df_ret,
                         dfMoranI,
                         by=c("modelo"="md")
                         )
    ########################################
    #### avaliação consolidada per se ######
    ########################################
    # predição a posteriori padronizado em quantils
    l_pred_post_summary <- lapply(names(lmd), \(li){
        f_predicao_inla(vmd = lmd[[li]],vsamples = l_samples_md[[li]])
        })
    names(l_pred_post_summary) <- names(lmd)
    if(FALSE){ # teste de avaliação
        teste <- sapply(names(l_pred_post_summary),\(li){
            df_topred <- l_pred_post_summary[[li]]
            cbind(
                count(df_topred,date_event,name = "c_week") %>% select(c_week) %>% distinct(),
                count(df_topred,cod_space,name = "c_cir") %>% select(c_cir) %>% distinct()
            )
        })
        cat(paste(capture.output(print(teste)), collapse = "\n"), "\n")
    }
    # conversão das predições da escala de número para de incidência e arrumação
    f_ij <- \(dfx,dfy=conso){
        vcols <- c("Median","LI","LS","LIb","LSb","Median_mv","consolidado")
        dfr <- left_join(dfx,dfy,by=c("cod_space","sepi","aepi")) %>%
            inner_join(.,y=dfpop,by=c("cod_space")) %>%
            relocate(sepi,aepi,.before = "Median") %>%
            mutate(
                consolidado = coalesce(consolidado, 0),
                across(all_of(vcols), ~ .x  * 100000/ pop)
            ) %>%
            select(-week,-pop) %>%
            rename(observed=consolidado,
                   "0.5"=Median,
                   "0.025"=LI,
                   "0.975"=LS,
                   "0.25"=LIb,
                   "0.75"=LSb)
        dfr$sample<-rep(1:length(dfr$cod_space))
        # pivot longer
        vcols <- c("0.5","0.025","0.975","0.25","0.75")
        modelo_full_cir<-pivot_longer(data=select(dfr,-sepi,-aepi),
                                      names_to="quantile",
                                      values_to = "predicted",
                                      names_transform = as.numeric,
                                      cols = all_of(vcols)
                                      )
        # return
        as_forecast_quantile(
            modelo_full_cir,
            observed = "observed",
            predicted = "predicted",
            quantile = "quantile"
        )
    }
    # predição pronta para as métricas do pacote scoreutils
    l_pred_post_summary <- lapply(l_pred_post_summary,f_ij)
    #
    # métricas usadas, por padrão a cobertura de interesse é a de 90%, nos escolhemos a de 95%
    lmetrics <- get_metrics(l_pred_post_summary[[1]])
    lmetrics[["interval_coverage_90"]] <- NULL
    lmetrics[["interval_coverage_95"]] <- purrr::partial( interval_coverage, interval_range = 95)
    lmetrics <- lmetrics[names(lmetrics)[c(1:6,8,7)]]
    #
    # rotina
    f_scores <- \(vscore){
        score(vscore,metrics=lmetrics) %>%
            summarise_scores(by=c("sample"),na.rm=TRUE)
    }
    lres_consolidado <- lapply(l_pred_post_summary,f_scores)
    f_return <- \(vnm){
        dfconso <- lres_consolidado[[vnm]]
        dfpred <- l_pred_post_summary[[vnm]] %>%
            filter(quantile_level==0.5) %>%
            rename(Median = predicted) %>%
            select(-quantile_level)
        inner_join(dfpred,dfconso,by="sample") %>%
            select(-sample) %>%
            relocate(Median,.before="Median_mv") %>%
            as.data.frame()
    }
    lres_final <- lapply(names(lres_consolidado),f_return)
    names(lres_final) <- names(lres_consolidado)
    # return
    lret <- list(
        "tab_sel" = df_ret,
        "metricas_predicao"=lres_final
    )
    saveRDS(lret,
            file=paste0("C:/Users/dpmori/Desktop/ROTINA_QUARTA/rotina_quarta/",
                        path_file(vpathmd))
            )
    cat("resultado em:",
        gsub("modelos_ajustados","avaliacao_oportuna_e_consolidada",vpathmd))
}
#####
if(FALSE){
    lapply(lmd_prontos,f_aval_oport_e_prep)
}
if(FALSE){
    plan(multisession, workers = 10)
    future_lapply(lmd_prontos,
                  f_aval_oport_e_prep,
                  future.seed=TRUE,
                  future.globals = TRUE
    )
    plan(sequential)
}