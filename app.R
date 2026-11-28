library(shiny)
library(bslib)

ui <- page_sidebar(
	title = "Response-adaptive allocation for stage - 1",
	sidebar = sidebar(sliderInput("theta_A", "theta_A (true success probability of A)", 
						min = 0.05, max = 0.95, value = 0.7, step = 0.05),
				sliderInput("theta_B", "theta_B (true success probability of B)", 
						min = 0.05, max = 0.95, value = 0.4, step = 0.05),
				numericInput("n", "Number of patients",
						value = 200, min = 10, max = 5000),
				numericInput("n0", "Burn-in per treatment", value = 6, min = 6),
				numericInput("seed", "Random seed", value = 1),
				actionButton("run", "Run trial")
	),
	card(card_header("Allocation probability"), plotOutput("path")),
	card(card_header("Trial summary"), tableOutput("summary"))
)

server <- function(input, output, session) {
	sim <- reactive({
		validate(need(input$n > 2 * input$n0, "Number of patients must exceed 2 × burn-in."))
		set.seed(input$seed)
		d <- simulate_stage1(input$theta_A, input$theta_B, input$n, input$n0)
		list(data = d,
			theta_A = input$theta_A, theta_B = input$theta_B, n0 = input$n0, seed = input$seed
		)
	}) |> bindEvent(input$run)
	output$path <- renderPlot({
		s <- sim()
		d <- s$data
		par(mfrow = c(1, 2))
		plot(d$patient, d$prob_A, type = "l", ylim = c(0, 1),
     			xlab = "Patient", ylab = "P(allocate A)",
     			main = sprintf("theta_A = %.2f, theta_B = %.2f", input$theta_A, input$theta_B))
		abline(h = R_A(input$theta_A, input$theta_B), lty = 2, col = "red")
		abline(v = 2 * input$n0 + 0.5, lty = 3)
	})
	output$summary <- renderTable({
		s <- sim()
		d <- s$data
		isA <- d$treatment == "A"                  # TRUE/FALSE for each patient
		adapt <- -seq_len(2 * input$n0)            # drops the burn-in rows when used as an index

		n_A <- sum(isA)                          # TRUE counts as 1, so this counts A patients
		n_B <- sum(!isA)
		prop_A <- mean(isA[adapt])                 # proportion on A after the burn-in
		target <- R_A(input$theta_A, input$theta_B)
		th_A <- 1 / mean(d$response[isA])         # MLE from all A responses
		th_B <- 1 / mean(d$response[!isA])

		data.frame(
  			Quantity = c("Patients on A", "Patients on B", "Proportion on A (after burn-in)",
				"Target R_A", "Final thetahat_A", "Final thetahat_B"),
			Value = c(n_A, n_B, sprintf("%.3f", prop_A), sprintf("%.3f", target),
				sprintf("%.3f", th_A), sprintf("%.3f", th_B))
		)
	})
}

shinyApp(ui, server)