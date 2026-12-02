library(shiny)
library(bslib)

ui <- page_navbar(
		title = "Response-adaptive crossover design",
		header = tags$head(tags$style(HTML("
					.value-box-title { font-size: 0.9rem; }
					.value-box-value { font-size:1.6rem; }
					")
				)
			),
		nav_panel("Single trial",
    			layout_sidebar(
      				sidebar = sidebar(width = 220,
        						sliderInput("theta_A", "theta_A (true success probability of A)",
                    						min = 0.05, max = 0.95, value = 0.7, step = 0.05),
        						sliderInput("theta_B", "theta_B (true success probability of B)",
                    						min = 0.05, max = 0.95, value = 0.4, step = 0.05),
        						numericInput("n", "Number of patients", value = 200, min = 10, max = 5000),
        						numericInput("n0", "Burn-in per treatment", value = 6, min = 1),
        						numericInput("seed", "Random seed", value = 1),
        						actionButton("run", "Run trial")
      						),                                        # closes sidebar
					card(card_header("Allocation probability"), plotOutput("path")),
					card(card_header("Trial summary"), tableOutput("summary"))
    					)                                           # closes layout_sidebar
				),                                            # closes nav_panel 1
		nav_panel("Operating characteristics",
			layout_sidebar(
					sidebar = sidebar(width = 220,
        						sliderInput("oc_theta_A", "theta_A (true success probability of A)",
                    						min = 0.05, max = 0.95, value = 0.7, step = 0.05),
        						sliderInput("oc_theta_B", "theta_B (true success probability of B)",
                    						min = 0.05, max = 0.95, value = 0.4, step = 0.05),
        						numericInput("oc_n", "Number of patients", value = 200, min = 10, max = 1000),
        						numericInput("oc_n0", "Burn-in per treatment", value = 6, min = 1),
							sliderInput("oc_M", "Number of trials", value = 1000, min = 100, max = 2000, step = 100),
        						numericInput("oc_seed", "Random seed", value = 1),
        						actionButton("oc_run", "Run simulations")
      						),
					layout_column_wrap(
							width = "180px", fill = FALSE,
							value_box(title = "Allocations to A",
								value = textOutput("vb_alloc"),
								textOutput("vb_alloc_sub")
								),
							value_box(title = textOutput("vb_rej_title"),
								value = textOutput("vb_rej"),
								textOutput("vb_rej_sub")
								),
							value_box(title = "Patients on the inferior arm",
								value = textOutput("vb_inf"),
								textOutput("vb_inf_sub")
								)
							)
					)
				)                                             # closes nav_panel 2
)                                               # closes page_navbar

server <- function(input, output, session) {
	sim <- reactive({
		validate(need(input$n > 2 * input$n0, "Number of patients must exceed 2 times burn-in."))
		set.seed(input$seed)
		d <- simulate_stage1(input$theta_A, input$theta_B, input$n, input$n0)
		list(data = d,
			theta_A = input$theta_A, theta_B = input$theta_B, n0 = input$n0, seed = input$seed
		)
	}) |> bindEvent(input$run)
	output$path <- renderPlot({
		s <- sim()
		d <- s$data
		plot(d$patient, d$prob_A, type = "l", ylim = c(0, 1),
     			xlab = "Patient", ylab = "P(allocate A)",
     			main = sprintf("theta_A = %.2f, theta_B = %.2f", s$theta_A, s$theta_B))
		abline(h = R_A(s$theta_A, s$theta_B), lty = 2, col = "red")
		abline(v = 2 * s$n0 + 0.5, lty = 3)
	})
	output$summary <- renderTable({
		s <- sim()
		d <- s$data
		isA <- d$treatment == "A"                  # TRUE/FALSE for each patient
		adapt <- -seq_len(2 * s$n0)            # drops the burn-in rows when used as an index

		n_A <- sum(isA)                          # TRUE counts as 1, so this counts A patients
		n_B <- sum(!isA)
		prop_A <- mean(isA[adapt])                 # proportion on A after the burn-in
		target <- R_A(s$theta_A, s$theta_B)
		th_A <- 1 / mean(d$response[isA])         # MLE from all A responses
		th_B <- 1 / mean(d$response[!isA])

		data.frame(
  			Quantity = c("Patients on A", "Patients on B", "Proportion on A (after burn-in)",
				"Target R_A", "Final thetahat_A", "Final thetahat_B"),
			Value = c(n_A, n_B, sprintf("%.3f", prop_A), sprintf("%.3f", target),
				sprintf("%.3f", th_A), sprintf("%.3f", th_B))
		)
	})
	oc <- reactive({
		validate(
			need(input$oc_n > 2 * input$oc_n0, "Number of patients must exceed 2 times burn-in."),
			need(input$oc_n <= 1000, "Please keep the number of patients at 1000 or fewer.")
			)

		set.seed(input$oc_seed)

		res <- withProgress(message = "Running simulations...", {
			run_simulations(input$oc_theta_A, input$oc_theta_B, input$oc_n, input$oc_n0, input$oc_M)
			})

		list(res = res,
			summary = summarise_sims(res),
			theta_A = input$oc_theta_A, theta_B = input$oc_theta_B,
			n = input$oc_n, n0 = input$oc_n0
			)
	}) |> bindEvent(input$oc_run)

	output$vb_alloc <- renderText({
						s <- oc()
						sprintf("%.3f", s$summary$mean_prop_A)
						})
	output$vb_alloc_sub <- renderText({
						s <- oc()
						sprintf("Target R_A = %.3f, SD %.3f", R_A(s$theta_A, s$theta_B),
						s$summary$sd_prop_A)
						})

	output$vb_rej_title <- renderText({
						s <- oc()
						if(s$theta_A == s$theta_B) "Type I error" else "Power"
						})
	output$vb_rej <- renderText({
						s <- oc()
						sprintf("%.3f", s$summary$rej_rate)
						})
	output$vb_rej_sub <- renderText({
						s <- oc()
						sprintf("Z1 > 1.645, MC SE %.3f", s$summary$mc_se)
						})

	output$vb_inf <- renderText({
						s <- oc()
						count <- inferior_count(s$theta_A, s$theta_B, s$n, s$n0, s$summary$mean_prop_A)
						if(is.na(count)) "n/a" else sprintf("%.1f of %d", count, s$n)
						})
	output$vb_inf_sub <- renderText({
						s <- oc()
						sprintf("Equal allocation: %g", s$n / 2)
						})
}

shinyApp(ui, server)