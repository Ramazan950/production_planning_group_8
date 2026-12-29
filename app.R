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
                 ),
                 navbarMenu("Facility Layout",
                            tabPanel("From-To Chart", facility_layout_ui("layout", "fromto")),
                            tabPanel("Assignment Model", facility_layout_ui("layout", "assignment")),
                            tabPanel("Pairwise Exchange (CRAFT)", facility_layout_ui("layout", "exchange"))
                 ),
                 navbarMenu("Facility Location",
                            tabPanel("Factor Rating and Break-Even", facility_location_ui("location", "rating")),
                            tabPanel("Load-Distance and Centre of Gravity", facility_location_ui("location", "load")),
                            tabPanel("Single New Facility", facility_location_ui("location", "single"))
                 ),
                 navbarMenu("Inventory Planning",
                            tabPanel("ABC Analysis", inventory_planning_ui("inventory", "abc")),
                            tabPanel("EOQ and Reorder Point", inventory_planning_ui("inventory", "eoq")),
                            tabPanel("Production Lot Size (EPQ)", inventory_planning_ui("inventory", "epq")),
                            tabPanel("Quantity Discount", inventory_planning_ui("inventory", "discount")),
                            tabPanel("Single Period (Newsvendor)", inventory_planning_ui("inventory", "newsvendor"))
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

  facility_layout_server("layout")
  facility_location_server("location")

  inventory_planning_server("inventory")
}

shinyApp(ui, server)
