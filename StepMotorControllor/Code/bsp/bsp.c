#include "bsp.h"
#include "usart.h"
#include "stm32g0xx_hal_def.h"
#include "string.h"


step step1={0}, step2={0};

static void step_forward(step *step);
static void step_backward(step *step);
static void step_makestep(step *step);

void step_init(step *step)
{
    
    if(step == &step1)
    {
        step->p1_port = step_g1_p1_GPIO_Port;
        step->p2_port = step_g1_p2_GPIO_Port;
        step->p3_port = step_g1_p3_GPIO_Port;
        step->p4_port = step_g1_p4_GPIO_Port;

        step->p1_pin = step_g1_p1_Pin;
        step->p2_pin = step_g1_p2_Pin;
        step->p3_pin = step_g1_p3_Pin;
        step->p4_pin = step_g1_p4_Pin;
    }
    if(step == &step2)
    {
        step->p1_port = step_g2_p1_GPIO_Port;
        step->p2_port = step_g2_p2_GPIO_Port;
        step->p3_port = step_g2_p3_GPIO_Port;
        step->p4_port = step_g2_p4_GPIO_Port;

        step->p1_pin = step_g2_p1_Pin;
        step->p2_pin = step_g2_p2_Pin;
        step->p3_pin = step_g2_p3_Pin;
        step->p4_pin = step_g2_p4_Pin;
    }

    step->last_step_time = 0;
    step->next_step_time = 0;
    step->step_time = 0xffff;
    
    step->target_pos = 0;
    step->cur_pos = 0;
    step->state = idle; 
    step->step_state = AB;
}

void step_release(step *step)
{
	HAL_GPIO_WritePin(step->p1_port, step->p1_pin, GPIO_PIN_RESET);
	HAL_GPIO_WritePin(step->p2_port, step->p2_pin, GPIO_PIN_RESET);
	HAL_GPIO_WritePin(step->p3_port, step->p3_pin, GPIO_PIN_RESET);
	HAL_GPIO_WritePin(step->p4_port, step->p4_pin, GPIO_PIN_RESET);
}

void step_setpos(step *step, uint16_t target_pos)
{
    step->target_pos = target_pos;
}

void step_setspeed(step *step, uint16_t target_speed)
{
	step->step_time=target_speed;
}

void step_handle(step *step)
{
    if(step->cur_pos == step->target_pos)
    {
        step->state = idle;
				step_release(step);
        return;
    }
    
    if(HAL_GetTick() > step->next_step_time)//
    { 
        step->last_step_time = HAL_GetTick();
        step->next_step_time = step->last_step_time + step->step_time;
        //call forward function here
        if(step->cur_pos < step->target_pos)//forwards
        {
            step->state = busy;
            step_forward(step);
            step->cur_pos++;
        }
        if(step->cur_pos > step->target_pos)//backwards
        {
            step->state = busy;
            step_backward(step);
            step->cur_pos--;
        }
    }
    /*
    if(step->cur_pos < step->target_pos)//forwards
    {
        if(HAL_GetTick() > step->next_step_time)//
        { 
            step->last_step_time = HAL_GetTick();
            step->next_step_time = step->last_step_time + step->step_time;
            //call forward function here
            step_forward(step);
            step->cur_pos++;
        }
    }
    if(step->cur_pos > step->target_pos)//backwards
    {
        if(HAL_GetTick() > step->next_step_time)//
        { 
            step->last_step_time = HAL_GetTick();
            step->next_step_time = step->last_step_time + step->step_time;
            //call backward function here
            step_backward(step);
            step->cur_pos--;
        }
    }*/
}

static void step_forward(step *step)
{
    step->step_state++;

    if(step->step_state > DA)
    {
        step->step_state = AB;
    }
    step_makestep(step);
}

static void step_backward(step *step)
{
    step->step_state--;

    if(step->step_state < AB)
    {
        step->step_state = DA;
    }
    step_makestep(step);
}

static void step_makestep(step *step)
{
    switch(step->step_state)
    {
        case(AB):
            HAL_GPIO_WritePin(step->p1_port, step->p1_pin, GPIO_PIN_SET);
            HAL_GPIO_WritePin(step->p2_port, step->p2_pin, GPIO_PIN_SET);
            HAL_GPIO_WritePin(step->p3_port, step->p3_pin, GPIO_PIN_RESET);
            HAL_GPIO_WritePin(step->p4_port, step->p4_pin, GPIO_PIN_RESET);
            break;

        case(BC):
            HAL_GPIO_WritePin(step->p1_port, step->p1_pin, GPIO_PIN_RESET);
            HAL_GPIO_WritePin(step->p2_port, step->p2_pin, GPIO_PIN_SET);
            HAL_GPIO_WritePin(step->p3_port, step->p3_pin, GPIO_PIN_SET);
            HAL_GPIO_WritePin(step->p4_port, step->p4_pin, GPIO_PIN_RESET);
            break;

        case(CD):
            HAL_GPIO_WritePin(step->p1_port, step->p1_pin, GPIO_PIN_RESET);
            HAL_GPIO_WritePin(step->p2_port, step->p2_pin, GPIO_PIN_RESET);
            HAL_GPIO_WritePin(step->p3_port, step->p3_pin, GPIO_PIN_SET);
            HAL_GPIO_WritePin(step->p4_port, step->p4_pin, GPIO_PIN_SET);
            break;

        case(DA):
            HAL_GPIO_WritePin(step->p1_port, step->p1_pin, GPIO_PIN_SET);
            HAL_GPIO_WritePin(step->p2_port, step->p2_pin, GPIO_PIN_RESET);
            HAL_GPIO_WritePin(step->p3_port, step->p3_pin, GPIO_PIN_RESET);
            HAL_GPIO_WritePin(step->p4_port, step->p4_pin, GPIO_PIN_SET);
            break;
    }
    
}


//define a rs485 structure variable
rs485_t rs485={0};//allcate memory for the variable

//
void rs485_init(rs485_t *obj)
{
	if(obj==&rs485)
	{
		obj->uart= &huart1;//importante!
		obj->dir_port=rs485_dir_GPIO_Port;
		obj->dir_pin=rs485_dir_Pin;
	}
	
	obj->rxcnt=0;
	obj->txcnt=0;
}

//control the direction of transfer or receive 
void rs485_txen(rs485_t *obj)
{
	
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_SET);//write this line 6 times to ensure enough time for capacitor charge or recharge
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_SET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_SET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_SET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_SET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_SET);
	
}
void rs485_rxen(rs485_t *obj)
{
	
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_RESET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_RESET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_RESET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_RESET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_RESET);
	HAL_GPIO_WritePin(obj->dir_port, obj->dir_pin, GPIO_PIN_RESET);
	
}

modbus_t modbus1={0};

void modbus_init(modbus_t *obj)
{
	if(obj==&modbus1)
	{
		obj->rs485=&rs485;
		rs485_init(obj->rs485);
		HAL_UARTEx_ReceiveToIdle_IT(obj->rs485->uart,obj->rs485->rxbuf,32);
		obj->add=101;
	}
	
	obj->add_rec=0;
	obj->fun=0;
	obj->reg_add=0;
	obj->byte_cnt=0;
	obj->reg_cnt=0;
	obj->reg_data=(uint8_t*)(obj->rs485->rxbuf);
	obj->crc_calc=0;
	obj->crc_rec=0;

}


static void modbus_parse(modbus_t *obj)//only parse for receive data(Big-endian)
{
	//obj->add_rec=obj->rs485->rxbuf[0];
	//obj->fun=obj->rs485->rxbuf[1];
	//obj->reg_add=*((uint16_t*)(&(obj->rs485->rxbuf[2])));
	//obj->reg_cnt=*((uint16_t*)(&(obj->rs485->rxbuf[4])));
	//obj->byte_cnt=obj->rs485->rxbuf[6];
	//obj->reg_data=(uint16_t*)(&(obj->rs485->rxbuf[7]));
	//obj->crc_rec=*((uint16_t*)(&(obj->rs485->rxbuf[obj->rs485->rxcnt-2])));
	//(obj->rs485->rxbuf[3]<<8 | obj->rs485->rxbuf[2])
	obj->add_rec=obj->rs485->rxbuf[0];
	obj->fun=obj->rs485->rxbuf[1];
	obj->reg_add=((uint16_t)obj->rs485->rxbuf[2] << 8) | obj->rs485->rxbuf[3];
	
	if(obj->fun==0x10)
	{
		obj->reg_cnt=((uint16_t)obj->rs485->rxbuf[4] << 8) | obj->rs485->rxbuf[5];
		obj->byte_cnt=obj->rs485->rxbuf[6];
		obj->reg_data=(uint8_t*)(obj->rs485->rxbuf+7);
	}
	if(obj->fun==0x03)
	{
		obj->reg_cnt=((uint16_t)obj->rs485->rxbuf[4] << 8) | obj->rs485->rxbuf[5];
	}
	//reg_data move to 0x10     2026-may-16
	//obj->crc_rec=__REVSH(obj->rs485->rxbuf[obj->rs485->rxcnt-2]);
	obj->crc_rec=((uint16_t)obj->rs485->rxbuf[obj->rs485->rxcnt - 1] << 8) | obj->rs485->rxbuf[obj->rs485->rxcnt - 2];
}

HAL_StatusTypeDef modbus_handle(modbus_t *obj)
{
	modbus_parse(obj);
	
	if(obj->add!=obj->add_rec)
	{
		return HAL_ERROR;
	}
	
	//crc check
	#define CRC_EN
	#ifdef CRC_EN
	obj->crc_calc=HAL_CRC_Calculate(&hcrc,(const uint32_t*)(obj->rs485->rxbuf),obj->rs485->rxcnt-2);
	if(obj->crc_calc!=obj->crc_rec)
	{
		return HAL_ERROR;
	}
	#endif
	
	switch(obj->fun)
	{
		case 0x10:
			step_setpos(&step1,((uint16_t)obj->reg_data[0] << 8) | obj->reg_data[1]);
			step_setspeed(&step1,((uint16_t)obj->reg_data[2] << 8) | obj->reg_data[3]);
			step_setpos(&step2,((uint16_t)obj->reg_data[4] << 8) | obj->reg_data[5]);
			step_setspeed(&step2,((uint16_t)obj->reg_data[6] << 8) | obj->reg_data[7]);

			rs485_txen(obj->rs485);
			memcpy(obj->rs485->txbuf,obj->rs485->rxbuf,6);
			obj->crc_calc=HAL_CRC_Calculate(&hcrc,(const uint32_t*)(obj->rs485->rxbuf),6);
			memcpy(obj->rs485->txbuf+6,&(obj->crc_calc),2);
			HAL_UART_Transmit(obj->rs485->uart,obj->rs485->txbuf,8,200);
			rs485_rxen(obj->rs485);
			return HAL_OK;
		
		case 0x03:
			rs485_txen(obj->rs485);
			obj->rs485->txbuf[0]=obj->add;
			obj->rs485->txbuf[1]=0x03;
			obj->rs485->txbuf[2]=2*obj->reg_cnt;
		
			obj->rs485->txbuf[3]=(step1.state==busy)?0x00:0xff;
			obj->rs485->txbuf[4]=(step2.state==busy)?0x00:0xff;
		
			obj->crc_calc=HAL_CRC_Calculate(&hcrc,(const uint32_t*)(obj->rs485->txbuf),5);
			memcpy(obj->rs485->txbuf+5,&(obj->crc_calc),2);
			HAL_UART_Transmit(obj->rs485->uart,obj->rs485->txbuf,7,200);
			rs485_rxen(obj->rs485);
		
			return HAL_OK;
		// 0x00 indicate step1 busy, 0xff indicate idle
		
		default:
			return HAL_ERROR;
	}
}

void HAL_UARTEx_RxEventCallback(UART_HandleTypeDef *huart,uint16_t Size)
{
	if(huart == modbus1.rs485->uart)
  {
		if(huart->RxEventType == HAL_UART_RXEVENT_IDLE)
		{
			modbus1.rs485->rxcnt=Size;
			//modbus_parse(&modbus1);
			modbus_handle(&modbus1);
			HAL_UARTEx_ReceiveToIdle_IT(modbus1.rs485->uart,modbus1.rs485->rxbuf,32);
		}
  }
}