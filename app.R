library(shiny)

ui <- navbarPage("Production Planning",
                 tabPanel("Learning Curve", learning_curve_ui("learning_curve")),
                 navbarMenu("Forecasting",
                            tabPanel("Stationary Series", forecasting_ui("fc_stationary", "stationary")),
                            tabPanel("Trend Series", forecasting_ui("fc_trend", "trend")),
                            tabPanel("Seasonal Series", forecasting_ui("fc_seasonal", "seasonal")),
                            tabPanel("Box-Jenkins", forecasting_ui("fc_boxjenkins", "boxjenkins"))
                 ),
                 navbarMenu("Aggregate Planning",
                            tabPanel("Data and Costs", aggregate_planning_ui("aggregate", "data")),
                            tabPanel("Heuristic Plans", aggregate_planning_ui("aggregate", "heuristic")),
                            tabPanel("Linear Programming", aggregate_planning_ui("aggregate", "lp")),
                            tabPanel("Transportation Method", aggregate_planning_ui("aggregate", "transport")),
                            tabPanel("Disaggregation", aggregate_planning_ui("aggregate", "disaggregation"))
                 )
)

server <- function(input, output, session) {
  learning_curve_server("learning_curve")

  # The uploaded data is shared by the four forecasting pages
  forecast_data <- forecasting_store()
  forecasting_server("fc_stationary", "stationary", forecast_data)
  forecasting_server("fc_trend", "trend", forecast_data)
  forecasting_server("fc_seasonal", "seasonal", forecast_data)
  forecasting_server("fc_boxjenkins", "boxjenkins", forecast_data)

  aggregate_planning_server("aggregate")
}

shinyApp(ui, server)
